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

#define FR(F) (func_retain(F))

///////////////////////////////////////////////

static long long int __func_struct_new=0;
static long long int __func_struct_del=0;

/**
 @if en
 @brief Construct struct.
 @return Raw structure paired with func_struct_del().
 @details Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t * result = func_struct_new();
 @endcode
 @see func.c
 @else
 @brief 構造体を生成。
 @return func_struct_del() に対応する構造体。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_struct_new();
 @endcode
 @see func.c
 @endif
 */
func_t *func_struct_new(void)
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
 @brief Symbolic expressions: struct del.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `NULL`.
 @code{.c}
 func_t * result = func_struct_del(f);
 @endcode
 @see func.c
 @else
 @brief 数式処理の構造体・解放。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `NULL`。
 @code{.c}
 func_t * result = func_struct_del(f);
 @endcode
 @see func.c
 @endif
 */
func_t *func_struct_del(func_t *f)
{
  __func_struct_del++;
  free(f);
  return NULL;
}

/**
 @if en
 @brief Symbolic expressions: new del check sum.
 @return Result of type int.
 @details Return expressions include `(int)(__func_struct_new-__func_struct_del)`.
 @code{.c}
 int result = func_new_del_check_sum();
 @endcode
 @see func.c
 @else
 @brief 数式処理の生成・解放・検査・sum。
 @return int 型の結果。
 @details 戻り式の例は `(int)(__func_struct_new-__func_struct_del)`。
 @code{.c}
 int result = func_new_del_check_sum();
 @endcode
 @see func.c
 @endif
 */
int func_new_del_check_sum()
{
  return (int)(__func_struct_new-__func_struct_del);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Create an expression with the requested operator and its minimum arity.
 @param[in] op Operator name.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_new(op);
 @endcode
 @see char_eq(), func_struct_new(), char_new(), func_p_new(), func_a_new()
 @else
 @brief 演算子名とその最小引数数で式を生成。
 @param[in] op 演算子名。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_new(op);
 @endcode
 @see char_eq(), func_struct_new(), char_new(), func_p_new(), func_a_new()
 @endif
 */
func_t *func_new(char *op)
{
  func_t *f=NULL;
  if(op==NULL || char_eq(op,"NULL") || char_eq(op,"null")){ return f; }
  f=func_struct_new();
  f->op=char_new(op," \t\n");
  func_p_new(f);
  func_a_new(f,func_find_amin(f));
  return f;
}

/**
 @if en
 @brief Drop one reference and release the node and children when the count reaches zero.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `NULL`.
 @code{.c}
 func_t * result = func_del(f);
 @endcode
 @see func_a_del(), func_p_del(), char_del(), func_struct_del()
 @else
 @brief 参照を一つ減らし、ゼロになれば子と本体を解放。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `NULL`。
 @code{.c}
 func_t * result = func_del(f);
 @endcode
 @see func_a_del(), func_p_del(), char_del(), func_struct_del()
 @endif
 */
func_t *func_del(func_t *f)
{
  if(f==NULL) return NULL;
  f->count--;
  if(f->count<=0){
    func_a_del(f);         // 1st (The order is important!)
    func_p_del(f);         // 2nd
    f->op=char_del(f->op); // 3rd
    f=func_struct_del(f);  // finished
  }
  return NULL;
}

/**
 @if en
 @brief Copy operator, payload and arguments, then release the input reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`.
 @code{.c}
 func_t * result = func_clone(g);
 @endcode
 @see func_struct_new(), char_new(), func_p_clone(), func_a_clone(), func_del()
 @else
 @brief 演算子、付加データ、引数を複製して入力参照を解放。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_clone(g);
 @endcode
 @see func_struct_new(), char_new(), func_p_clone(), func_a_clone(), func_del()
 @endif
 */
func_t *func_clone(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL){ return f; }
  f=func_struct_new();
  f->op=char_new(g->op," \t\n");
  func_p_clone(f,g);
  func_a_clone(f,g);
  g=func_del(g);
  return f;
}

/**
 @if en
 @brief Increment the reference count and return the same node.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_retain(f);
 @endcode
 @see func.c
 @else
 @brief 参照数を一つ増やし同じノードを返す。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_retain(f);
 @endcode
 @see func.c
 @endif
 */
func_t *func_retain(func_t *f)
{
  if(f!=NULL){ f->count++; }
  return f;
}

/**
 @if en
 @brief Release f and return g without incrementing its count.
 @param[in] f Transfer one owned reference.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_replace(f, g);
 @endcode
 @see func_del()
 @else
 @brief f を解放し g の参照数を増やさずに返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_replace(f, g);
 @endcode
 @see func_del()
 @endif
 */
func_t *func_replace(func_t *f, func_t *g)
{
  f=func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_p_new(f);
 @endcode
 @see func_p_del(), func_find_p_new()
 @else
 @brief 付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_p_new(f);
 @endcode
 @see func_p_del(), func_find_p_new()
 @endif
 */
void func_p_new(func_t *f)
{
  func_set_t *p_new=NULL;
  if(f==NULL) return;
  if(f->p.mem!=NULL){ func_p_del(f); }
  p_new=func_find_p_new(f);
  if(p_new!=NULL){
    p_new(f);
  }
}

/**
 @if en
 @brief Symbolic expressions: p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_p_del(f);
 @endcode
 @see func_find_p_del()
 @else
 @brief 数式処理の付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_p_del(f);
 @endcode
 @see func_find_p_del()
 @endif
 */
void func_p_del(func_t *f)
{
  func_set_t *p_del=NULL;
  if(f==NULL) return;
  p_del=func_find_p_del(f);
  if(p_del!=NULL && f->p.mem!=NULL){ p_del(f); }
  if(f->p.mem!=NULL){ FUNC_ERROR_ARG1("func_p_del",f); }
}

/**
 @if en
 @brief Symbolic expressions: p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value.
 @code{.c}
 func_p_clone(f, g);
 @endcode
 @see func_p_del(), func_find_p_clone()
 @else
 @brief 数式処理の付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。
 @code{.c}
 func_p_clone(f, g);
 @endcode
 @see func_p_del(), func_find_p_clone()
 @endif
 */
void func_p_clone(func_t *f, func_t *g)
{
  func_set2_t *p_clone=NULL;
  if(f==NULL || g==NULL) return;
  if(f->p.mem!=NULL){ func_p_del(f); }
  p_clone=func_find_p_clone(f);
  if(p_clone!=NULL){ p_clone(f,g); }
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: ptype.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `FUNC_P_NULL`, `f->ptype`.
 @code{.c}
 int result = func_ptype(f);
 @endcode
 @see func.c
 @else
 @brief 数式処理のデータ型。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `FUNC_P_NULL`, `f->ptype`。
 @code{.c}
 int result = func_ptype(f);
 @endcode
 @see func.c
 @endif
 */
int func_ptype(func_t *f)
{
  if(f==NULL){ return FUNC_P_NULL; }
  return f->ptype;
}

/**
 @if en
 @brief Symbolic expressions: op.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Return expressions include `f->op`.
 @code{.c}
 char * result = func_op(f);
 @endcode
 @see func.c
 @else
 @brief 数式処理の演算子。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 戻り式の例は `f->op`。
 @code{.c}
 char * result = func_op(f);
 @endcode
 @see func.c
 @endif
 */
char *func_op(func_t *f)
{
  if(f==NULL){ return "NULL"; }
  if(f->op==NULL){ return "null"; }
  return f->op;
}

/**
 @if en
 @brief Symbolic expressions: is.
 @param[in] f Expression node f.
 @param[in] op Operator name.
 @return Result of type int.
 @details Return expressions include `0`, `1`, `char_eq(f->op,op)`.
 @code{.c}
 int result = func_is(f, op);
 @endcode
 @see char_eq()
 @else
 @brief 数式処理の判定。
 @param[in] f 式ノード f。
 @param[in] op 演算子名。
 @return int 型の結果。
 @details 戻り式の例は `0`, `1`, `char_eq(f->op,op)`。
 @code{.c}
 int result = func_is(f, op);
 @endcode
 @see char_eq()
 @endif
 */
int func_is(func_t *f, char *op)
{
  if(op==NULL)   { return 0; }  
  if(f==NULL)    { if(char_eq(op,"NULL")) return 1; else return 0; }
  if(f->op==NULL){ if(char_eq(op,"null")) return 1; else return 0; }
  return char_eq(f->op,op);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for coeff.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_coeff(f);
 @endcode
 @see func_in_complex()
 @else
 @brief 係数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_coeff(f);
 @endcode
 @see func_in_complex()
 @endif
 */
int func_is_coeff(func_t *f)
{
  if     (f==NULL)             { return 0; }
  else if(func_in_complex(f))  { return 1; }
  else                         { return 0; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: flatten.
 @param[in] f Transfer one owned reference.
 @param[in] op Operator name.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_flatten(f, op);
 @endcode
 @see func_is(), func_find_amax(), func_args_count_op(), func_asize(), func_new()
 @else
 @brief 数式処理の入れ子の平坦化。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] op 演算子名。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_flatten(f, op);
 @endcode
 @see func_is(), func_find_amax(), func_args_count_op(), func_asize(), func_new()
 @endif
 */
func_t *func_flatten(func_t *f, char *op)
{
  int i,j,k=0,redo;
  func_t *g=NULL;
  if(!func_is(f,op) || func_find_amax(f)!=FUNC_NOLIMIT){ FUNC_ERROR_ARG1("func_flatten",f); }
  k=func_args_count_op(f,op);
  if(k>func_asize(f)){    
    do{
      g=func_new(op);
      func_a_resize(g,k);
      if(func_has_power(g)){ func_set_power(g,func_power(f)); }
      for(k=0, i=0; i<func_asize(f); i++){
	if((func_has_power(f) && func_is(f->a[i],op) && func_power(f->a[i])==1) || (!func_has_power(f) && func_is(f->a[i],op))){
	  for(j=0; j<func_asize(f->a[i]); j++){
	    g->a[k++]=FR(f->a[i]->a[j]);
	  }
	}else{ g->a[k++]=FR(f->a[i]); }
      }
      k=func_args_count_op(g,op);
      if(k>func_asize(g)){ f=func_del(f); f=g; redo=1; }else{ redo=0; }
    }while(redo);
  }else{ g=FR(f); }
  f=func_del(f);
  return g;
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Construct arg1.
 @param[in] op Operator name.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`.
 @code{.c}
 func_t * result = func_arg1_new(op, g);
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 単項式を生成。
 @param[in] op 演算子名。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_arg1_new(op, g);
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_arg1_new(char *op, func_t *g)
{
  func_t *f=NULL;
  f=func_new(op);
  func_a_resize(f,1);
  f->a[0]=g;
  return f;
}

/**
 @if en
 @brief Construct arg2.
 @param[in] op Operator name.
 @param[in] g0 Transfer one owned reference.
 @param[in] g1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`.
 @code{.c}
 func_t * result = func_arg2_new(op, g0, g1);
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 二項式を生成。
 @param[in] op 演算子名。
 @param[in] g0 所有する参照を一つ渡す。
 @param[in] g1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_arg2_new(op, g0, g1);
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_arg2_new(char *op, func_t *g0, func_t *g1)
{
  func_t *f=NULL;
  f=func_new(op);
  func_a_resize(f,2);
  f->a[0]=g0;
  f->a[1]=g1;
  return f;
}

/////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `func_asize(f)`, `func_rvec_size(f)`, `func_cvec_size(f)`, `1`.
 @code{.c}
 int result = func_size(f);
 @endcode
 @see func_is_list(), func_is()
 @else
 @brief 数式処理の要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `func_asize(f)`, `func_rvec_size(f)`, `func_cvec_size(f)`, `1`。
 @code{.c}
 int result = func_size(f);
 @endcode
 @see func_is_list(), func_is()
 @endif
 */
int func_size(func_t *f)
{
  if     (func_is_list(f))  { return func_asize(f); }
  else if(func_is(f,"rvec")){ return func_rvec_size(f); }
  else if(func_is(f,"cvec")){ return func_cvec_size(f); }
  else                      { return 1; }
}

//////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify eval.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_eval_eval(g);
 @endcode
 @see func_is(), func_asize(), func_eval(), func_aget(), func_del()
 @else
 @brief 評価を評価・簡約。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_eval_eval(g);
 @endcode
 @see func_is(), func_asize(), func_eval(), func_aget(), func_del()
 @endif
 */
func_t *func_eval_eval(func_t *g)
{
  func_t *f=NULL;
  if(!func_is(g,"eval") || func_asize(g)!=1){ FUNC_ERROR_ARG1("func_eval_eval",g); }
  f=func_eval(FR(func_aget(g,0)));
  g=func_del(g);
  return f;
}

/**
 @if en
 @brief Evaluate child expressions recursively, then apply the operator callback.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_eval(f);
 @endcode
 @see func_clone(), func_asize(), func_aset(), func_find_eval(), func_del()
 @else
 @brief 子を再帰評価してから演算子の評価関数を適用。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_eval(f);
 @endcode
 @see func_clone(), func_asize(), func_aset(), func_find_eval(), func_del()
 @endif
 */
func_t *func_eval(func_t *f)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f!=NULL){
    g=func_clone(FR(f));
    for(i=0; i<func_asize(f); i++){
      func_aset(g,i,func_eval(FR(f->a[i])));
    }
    eval=func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  f=func_del(f);
  return g;
}

/**
 @if en
 @brief Build the operator descriptor for eval.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `eval = func_eval_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_eval_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief eval の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `eval = func_eval_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_eval_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_eval_new(void)
{
  func_t *f=func_builtin_new("eval");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->eval=func_eval_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////////////


//EOF
