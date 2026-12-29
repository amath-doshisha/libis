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

#define FR(F) (libis_func_retain(F))

///////////////////////////////////////////////

static long long int __func_struct_new=0;
static long long int __func_struct_del=0;

/**
 @if en
 @brief Allocate an empty expression structure with reference count one.
 @return Raw structure paired with libis_func_struct_del().
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_struct_new();
 @endcode
 @see func.c
 @else
 @brief 参照数 1 の空の式構造体を確保する。
 @return libis_func_struct_del() に対応する構造体。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_struct_new();
 @endcode
 @see func.c
 @endif
 */
func_t *libis_func_struct_new(void)
{
  func_t *f=NULL;
  f=(func_t*)malloc(sizeof(func_t)*1);
  if(f==NULL){ ERROR_AT; printf("Cannot allocate struct func_t.\n"); LIBIS_FAIL(); }
  f->count=1;
  f->op=NULL;
  f->n=0;
  f->a=NULL;
  f->ptype=FUNC_P_NULL;
  f->p.mem=NULL;
  __func_struct_new++;
  return f;
}

/**
 @if en
 @brief Free only the raw structure, without releasing its contents.
 @param[in] f Unshared raw structure with all contents already released, or NULL.
 @return NULL.
 @details This function ignores the reference count. Use libis_func_del() for ordinary expressions. NULL leaves the allocation balance unchanged.
 @code{.c}
 func_t * result = libis_func_struct_del(f);
 @endcode
 @see func.c
 @else
 @brief 内部の要素を解放せず構造体本体だけを解放する。
 @param[in] f 内部の要素をすべて解放済みで共有していない構造体、または NULL。
 @return NULL。
 @details 参照数を調べずに解放する。通常の式には libis_func_del() を使う。NULL を渡しても確保と解放の差は変わらない。
 @code{.c}
 func_t * result = libis_func_struct_del(f);
 @endcode
 @see func.c
 @endif
 */
func_t *libis_func_struct_del(func_t *f)
{
  if(f==NULL) return NULL;
  __func_struct_del++;
  free(f);
  return NULL;
}

/**
 @if en
 @brief Return the number of allocated expression structures minus the number freed.
 @return Allocation balance converted to int.
 @code{.c}
 int result = libis_func_new_del_check_sum();
 @endcode
 @see func.c
 @else
 @brief 式構造体の確保回数から解放回数を引いた値を返す。
 @return 確保回数と解放回数の差を int に変換した値。
 @code{.c}
 int result = libis_func_new_del_check_sum();
 @endcode
 @see func.c
 @endif
 */
int libis_func_new_del_check_sum(void)
{
  return (int)(__func_struct_new-__func_struct_del);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Create an expression with the requested operator and its minimum arity.
 @param[in] op Operator name.
 @return NULL for a null pointer or the names "NULL" and "null". Otherwise release the new expression with libis_func_del().
 @code{.c}
 func_t * result = libis_func_new(op);
 @endcode
 @see libis_char_eq(), libis_func_struct_new(), libis_char_new(), libis_func_p_new(), libis_func_a_new()
 @else
 @brief 演算子名とその最小引数数で式を生成。
 @param[in] op 演算子名。
 @return ポインタが NULL または名前が "NULL" か "null" なら NULL。それ以外は新しい式を返す。使用後に libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_new(op);
 @endcode
 @see libis_char_eq(), libis_func_struct_new(), libis_char_new(), libis_func_p_new(), libis_func_a_new()
 @endif
 */
func_t *libis_func_new(char *op)
{
  func_t *f=NULL;
  if(op==NULL || libis_char_eq(op,"NULL") || libis_char_eq(op,"null")){ return f; }
  f=libis_func_struct_new();
  f->op=libis_char_new(op," \t\n");
  libis_func_p_new(f);
  libis_func_a_new(f,libis_func_find_amin(f));
  return f;
}

/**
 @if en
 @brief Drop one reference and release the node and children when the count reaches zero.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_del(f);
 @endcode
 @see libis_func_a_del(), libis_func_p_del(), libis_char_del(), libis_func_struct_del()
 @else
 @brief 参照を一つ減らし、ゼロになれば子と本体を解放。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_del(f);
 @endcode
 @see libis_func_a_del(), libis_func_p_del(), libis_char_del(), libis_func_struct_del()
 @endif
 */
func_t *libis_func_del(func_t *f)
{
  if(f==NULL) return NULL;
  f->count--;
  if(f->count<=0){
    libis_func_a_del(f);         // 1st (The order is important!)
    libis_func_p_del(f);         // 2nd
    f->op=libis_char_del(f->op); // 3rd
    f=libis_func_struct_del(f);  // finished
  }
  return NULL;
}

/**
 @if en
 @brief Copy operator, payload and arguments, then release the input reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_clone(g);
 @endcode
 @see libis_func_struct_new(), libis_char_new(), libis_func_p_clone(), libis_func_a_clone(), libis_func_del()
 @else
 @brief 演算子、付加データ、引数を複製して入力参照を解放。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_clone(g);
 @endcode
 @see libis_func_struct_new(), libis_char_new(), libis_func_p_clone(), libis_func_a_clone(), libis_func_del()
 @endif
 */
func_t *libis_func_clone(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL){ return f; }
  f=libis_func_struct_new();
  f->op=libis_char_new(g->op," \t\n");
  libis_func_p_clone(f,g);
  libis_func_a_clone(f,g);
  g=libis_func_del(g);
  return f;
}

/**
 @if en
 @brief Increment the reference count and return the same node.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_retain(f);
 @endcode
 @see func.c
 @else
 @brief 参照数を一つ増やし同じノードを返す。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_retain(f);
 @endcode
 @see func.c
 @endif
 */
func_t *libis_func_retain(func_t *f)
{
  if(f!=NULL){ f->count++; }
  return f;
}

/**
 @if en
 @brief Release f and return g without incrementing its count.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_replace(f, g);
 @endcode
 @see libis_func_del()
 @else
 @brief f を解放し g の参照数を増やさずに返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を 1 つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_replace(f, g);
 @endcode
 @see libis_func_del()
 @endif
 */
func_t *libis_func_replace(func_t *f, func_t *g)
{
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Replace the payload using the operator’s initializer if available.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_p_new(f);
 @endcode
 @see libis_func_p_del(), libis_func_find_p_new()
 @else
 @brief 演算子の初期化関数があればそれを用いて付加データを作り直す。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_p_new(f);
 @endcode
 @see libis_func_p_del(), libis_func_find_p_new()
 @endif
 */
void libis_func_p_new(func_t *f)
{
  func_set_t *p_new=NULL;
  if(f==NULL) return;
  if(f->p.mem!=NULL){ libis_func_p_del(f); }
  p_new=libis_func_find_p_new(f);
  if(p_new!=NULL){
    p_new(f);
  }
}

/**
 @if en
 @brief Release the payload associated with the operator.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_p_del(f);
 @endcode
 @see libis_func_find_p_del()
 @else
 @brief 演算子に対応する付加データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_p_del(f);
 @endcode
 @see libis_func_find_p_del()
 @endif
 */
void libis_func_p_del(func_t *f)
{
  func_set_t *p_del=NULL;
  if(f==NULL) return;
  p_del=libis_func_find_p_del(f);
  if(p_del!=NULL && f->p.mem!=NULL){ p_del(f); }
  if(f->p.mem!=NULL){ FUNC_ERROR_ARG1("libis_func_p_del",f); }
}

/**
 @if en
 @brief Replace the payload of f using the operator’s copy callback and source g.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value.
 @code{.c}
 libis_func_p_clone(f, g);
 @endcode
 @see libis_func_p_del(), libis_func_find_p_clone()
 @else
 @brief 演算子の複製関数で g の付加データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。
 @code{.c}
 libis_func_p_clone(f, g);
 @endcode
 @see libis_func_p_del(), libis_func_find_p_clone()
 @endif
 */
void libis_func_p_clone(func_t *f, func_t *g)
{
  func_set2_t *p_clone=NULL;
  if(f==NULL || g==NULL) return;
  if(f->p.mem!=NULL){ libis_func_p_del(f); }
  p_clone=libis_func_find_p_clone(f);
  if(p_clone!=NULL){ p_clone(f,g); }
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the payload type or FUNC_P_NULL for a null node.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_ptype(f);
 @endcode
 @see func.c
 @else
 @brief 付加データの型を返す。ノードが NULL なら FUNC_P_NULL。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_ptype(f);
 @endcode
 @see func.c
 @endif
 */
int libis_func_ptype(func_t *f)
{
  if(f==NULL){ return FUNC_P_NULL; }
  return f->ptype;
}

/**
 @if en
 @brief Borrow the operator name, using "NULL" for a missing node and "null" for a missing operator.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @code{.c}
 char * result = libis_func_op(f);
 @endcode
 @see func.c
 @else
 @brief 演算子名を借用する。ノードがない場合は「NULL」、演算子がない場合は「null」を返す。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @code{.c}
 char * result = libis_func_op(f);
 @endcode
 @see func.c
 @endif
 */
char *libis_func_op(func_t *f)
{
  if(f==NULL){ return "NULL"; }
  if(f->op==NULL){ return "null"; }
  return f->op;
}

/**
 @if en
 @brief Match the operator name, distinguishing "NULL" for a missing node from "null" for a missing operator.
 @param[in] f Expression node f.
 @param[in] op Operator name.
 @return 1 for a match, 0 otherwise. A null op pointer never matches.
 @code{.c}
 int result = libis_func_is(f, op);
 @endcode
 @see libis_char_eq()
 @else
 @brief 演算子名を照合する。ノードなしの「NULL」と演算子なしの「null」を区別する。
 @param[in] f 式ノード f。
 @param[in] op 演算子名。
 @return 一致すれば 1、それ以外は 0。op が NULL ポインタなら常に 0。
 @code{.c}
 int result = libis_func_is(f, op);
 @endcode
 @see libis_char_eq()
 @endif
 */
int libis_func_is(func_t *f, char *op)
{
  if(op==NULL)   { return 0; }  
  if(f==NULL)    { if(libis_char_eq(op,"NULL")) return 1; else return 0; }
  if(f->op==NULL){ if(libis_char_eq(op,"null")) return 1; else return 0; }
  return libis_char_eq(f->op,op);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test whether f belongs to the complex coefficient domain.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_coeff(f);
 @endcode
 @see libis_func_in_complex()
 @else
 @brief f が複素数の係数として扱えるかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_coeff(f);
 @endcode
 @see libis_func_in_complex()
 @endif
 */
int libis_func_is_coeff(func_t *f)
{
  if     (f==NULL)             { return 0; }
  else if(libis_func_in_complex(f))  { return 1; }
  else                         { return 0; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Flatten nested applications of op.
 @param[in] f Transfer one owned reference.
 @param[in] op Operator of f with unlimited arity. Nested occurrences with a non-unit power are preserved.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_flatten(f, op);
 @endcode
 @see libis_func_is(), libis_func_find_amax(), libis_func_args_count_op(), libis_func_asize(), libis_func_new()
 @else
 @brief 入れ子になった演算子 op の引数を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] op f の演算子名。引数の個数に上限がないものを指定する。入れ子の式で指数が 1 でないものは展開しない。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_flatten(f, op);
 @endcode
 @see libis_func_is(), libis_func_find_amax(), libis_func_args_count_op(), libis_func_asize(), libis_func_new()
 @endif
 */
func_t *libis_func_flatten(func_t *f, char *op)
{
  int i,j,k=0,redo;
  func_t *g=NULL;
  if(!libis_func_is(f,op) || libis_func_find_amax(f)!=FUNC_NOLIMIT){ FUNC_ERROR_ARG1("libis_func_flatten",f); }
  k=libis_func_args_count_op(f,op);
  if(k>libis_func_asize(f)){
    do{
      g=libis_func_new(op);
      libis_func_a_resize(g,k);
      if(libis_func_has_power(g)){ libis_func_set_power(g,libis_func_power(f)); }
      for(k=0, i=0; i<libis_func_asize(f); i++){
	if((libis_func_has_power(f) && libis_func_is(f->a[i],op) && libis_func_power(f->a[i])==1) || (!libis_func_has_power(f) && libis_func_is(f->a[i],op))){
	  for(j=0; j<libis_func_asize(f->a[i]); j++){
	    g->a[k++]=FR(f->a[i]->a[j]);
	  }
	}else{ g->a[k++]=FR(f->a[i]); }
      }
      k=libis_func_args_count_op(g,op);
      if(k>libis_func_asize(g)){ f=libis_func_del(f); f=g; redo=1; }else{ redo=0; }
    }while(redo);
  }else{ g=FR(f); }
  f=libis_func_del(f);
  return g;
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Construct an application of op with argument g.
 @param[in] op Operator name accepted by libis_func_new() that allows one argument.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_arg1_new(op, g);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 引数 g を一つ持つ演算子 op の式を生成する。
 @param[in] op libis_func_new() で式を生成でき、引数を一つ取れる演算子名。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_arg1_new(op, g);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_arg1_new(char *op, func_t *g)
{
  func_t *f=NULL;
  f=libis_func_new(op);
  libis_func_a_resize(f,1);
  f->a[0]=g;
  return f;
}

/**
 @if en
 @brief Construct an application of op with arguments g0 and g1 in that order.
 @param[in] op Operator name accepted by libis_func_new() that allows two arguments.
 @param[in] g0 Transfer one owned reference.
 @param[in] g1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_arg2_new(op, g0, g1);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 引数 g0、g1 をこの順に持つ演算子 op の式を生成する。
 @param[in] op libis_func_new() で式を生成でき、引数を二つ取れる演算子名。
 @param[in] g0 所有する参照を一つ渡す。
 @param[in] g1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_arg2_new(op, g0, g1);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_arg2_new(char *op, func_t *g0, func_t *g1)
{
  func_t *f=NULL;
  f=libis_func_new(op);
  libis_func_a_resize(f,2);
  f->a[0]=g0;
  f->a[1]=g1;
  return f;
}

/////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return list or vector length, or one for other expressions.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_is()
 @else
 @brief リストとベクトルは要素数、それ以外の式は 1 を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_is()
 @endif
 */
int libis_func_size(func_t *f)
{
  if     (libis_func_is_list(f))  { return libis_func_asize(f); }
  else if(libis_func_is(f,"ivec")){ return libis_func_ivec_size(f); }
  else if(libis_func_is(f,"rvec")){ return libis_func_rvec_size(f); }
  else if(libis_func_is(f,"cvec")){ return libis_func_cvec_size(f); }
  else                      { return 1; }
}

//////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the single argument of an eval expression.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_eval_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_eval(), libis_func_aget(), libis_func_del()
 @else
 @brief eval 式の唯一の引数を評価する。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_eval_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_eval(), libis_func_aget(), libis_func_del()
 @endif
 */
func_t *libis_func_eval_eval(func_t *g)
{
  func_t *f=NULL;
  if(!libis_func_is(g,"eval") || libis_func_asize(g)!=1){ FUNC_ERROR_ARG1("libis_func_eval_eval",g); }
  f=libis_func_eval(FR(libis_func_aget(g,0)));
  g=libis_func_del(g);
  return f;
}

/**
 @if en
 @brief Evaluate child expressions recursively, then apply the operator callback.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_eval(f);
 @endcode
 @see libis_func_clone(), libis_func_asize(), libis_func_aset(), libis_func_find_eval(), libis_func_del()
 @else
 @brief 子を再帰評価してから演算子の評価関数を適用。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_eval(f);
 @endcode
 @see libis_func_clone(), libis_func_asize(), libis_func_aset(), libis_func_find_eval(), libis_func_del()
 @endif
 */
func_t *libis_func_eval(func_t *f)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f!=NULL){
    g=libis_func_clone(FR(f));
    for(i=0; i<libis_func_asize(f); i++){
      libis_func_aset(g,i,libis_func_eval(FR(f->a[i])));
    }
    eval=libis_func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Build the operator descriptor for eval.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `eval = libis_func_eval_eval`.
 @code{.c}
 func_t * result = libis_func_op_eval_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief eval の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `eval = libis_func_eval_eval`。
 @code{.c}
 func_t * result = libis_func_op_eval_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_eval_new(void)
{
  func_t *f=libis_func_builtin_new("eval");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->eval=libis_func_eval_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////////////


//EOF
