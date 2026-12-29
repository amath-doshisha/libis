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
#define FGET_SP(f) (func_get_split_part(f))
#define FGET_NB(f) (func_get_number_part(f))

//////////////////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse add syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_add_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 和の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_add_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_add_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"%+",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"+",BLK0,BLK1,SPC);
      if(strings_size(a)>0){
	g=func_add_new(strings_size(a));
	for(i=0; i<func_asize(g); i++){
	  func_aset(g,i,func_script(strings_at(a,i)));
	}
	g=func_add_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}


/////////////////////////////////////

static char *__func_add="add";

/////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for add.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ADD`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_add_eval`, `print = func_add_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_add_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief add の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ADD`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_add_eval`, `print = func_add_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_add_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_add_new(void)
{
  func_t *f=func_builtin_new(__func_add);
  func_builtin_p(f)->order=FUNC_ORDER_ADD;
  func_builtin_p(f)->amax=FUNC_NOLIMIT;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_add_eval;
  func_builtin_p(f)->print=func_add_print;
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Print the add representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_add_print(f);
 @endcode
 @see func_power(), func_asize(), func_is_bigint(), func_aget(), func_bigint_sgn()
 @else
 @brief 和を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_add_print(f);
 @endcode
 @see func_power(), func_asize(), func_is_bigint(), func_aget(), func_bigint_sgn()
 @endif
 */
void func_add_print(func_t *f)
{
  int i;
  if(func_power(f)!=1) printf("(");
  for(i=0; i<func_asize(f); i++){
    if(func_is_bigint(func_aget(f,i)) && func_bigint_sgn(func_aget(f,i))<0){ } // do nothing
    else if(func_is_mul(func_aget(f,i)) && func_asize(func_aget(f,i))>0 && func_is_bigint(func_aget(f,i)->a[0]) && func_bigint_sgn(func_aget(f,i)->a[0])<0){ } // do nothing
    else if(i>=1){ printf("+"); }
    if(func_is_add(func_aget(f,i)) && func_power(func_aget(f,i))==1){ printf("("); }
    func_print(func_aget(f,i));
    if(func_is_add(func_aget(f,i)) && func_power(func_aget(f,i))==1){ printf(")"); }
  }
  if(func_power(f)!=1) printf(")");
  func_print_hat(func_power(f));
}


/////////////////////////////////////

/**
 @if en
 @brief Test for add.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_add)`.
 @code{.c}
 int result = func_is_add(f);
 @endcode
 @see func_add.c
 @else
 @brief 和かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_add)`。
 @code{.c}
 int result = func_is_add(f);
 @endcode
 @see func_add.c
 @endif
 */
int func_is_add(func_t *f)
{
  return func_is(f,__func_add);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: add args collect.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_add_args_collect(f, fis);
 @endcode
 @see func_is_add(), func_asize(), func_mul_split_list(), func_aget(), func_aset()
 @else
 @brief 数式処理の和・引数列・同類項の整理。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_add_args_collect(f, fis);
 @endcode
 @see func_is_add(), func_asize(), func_mul_split_list(), func_aget(), func_aset()
 @endif
 */
void func_add_args_collect(func_t *f, func_is_t *fis)
{
  int i,j;
  func_t *g=NULL;
  if(!func_is_add(f)){ FUNC_ERROR_ARG1("func_add_args_collect",f); }
  // convert args to split list
  for(i=0; i<func_asize(f); i++){
    g=func_mul_split_list(FR(func_aget(f,i)),fis);
    func_aset(f,i,FR(g));
    g=func_del(g);
  }
  // add a arg to same arg
  for(i=0; i<func_asize(f); i++){
    for(j=i+1; func_aget(f,i)!=NULL && !func_is_one(func_aget(func_aget(f,i),1)) && j<func_asize(f); j++){
      if(func_aget(f,j)!=NULL && func_cmp(func_aget(func_aget(f,i),1),func_aget(func_aget(f,j),1))==0){
	g=func_list(2);
	func_aset(g,0,func_add(FR(func_aget(func_aget(f,i),0)),FR(func_aget(func_aget(f,j),0))));
	func_aset(g,1,FR(func_aget(func_aget(f,i),1)));
	func_aset(f,i,FR(g));
	func_adel(f,j);
	g=func_del(g);
      }
    }
  }
  // convert list to mul
  for(i=0; i<func_asize(f); i++){
    if(func_aget(f,i)!=NULL){
      g=func_mul(FR(func_aget(func_aget(f,i),0)),FR(func_aget(func_aget(f,i),1)));
      func_aset(f,i,FR(g));
      g=func_del(g);
    }
  }
  func_a_rm_null(f);
}

////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: add args.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @param[in] fin Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_add_args(f, fis, fin);
 @endcode
 @see func_is_add(), func_asize(), func_aget(), func_aset(), func_add()
 @else
 @brief 数式処理の和・引数列。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @param[in] fin 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_add_args(f, fis, fin);
 @endcode
 @see func_is_add(), func_asize(), func_aget(), func_aset(), func_add()
 @endif
 */
void func_add_args(func_t *f, func_is_t *fis, func_is_t *fin)
{
  int i,j;
  if(!func_is_add(f)){ FUNC_ERROR_ARG1("func_add_args",f); }
  for(i=0; i<func_asize(f); i++){
    for(j=0; fis(func_aget(f,i)) && j<func_asize(f); j++){
      if(i!=j && fin(func_aget(f,j))){
        func_aset(f,i,func_add(FR(func_aget(f,i)),FR(func_aget(f,j))));
	func_adel(f,j);
      }
    }
  }
  func_a_rm_null(f);
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify add.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_zero()`, `g`, `f`.
 @code{.c}
 func_t * result = func_add_eval(f);
 @endcode
 @see func_is_add(), func_flatten(), func_add_args(), func_add_args_collect(), func_a_rm_op()
 @else
 @brief 和を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_zero()`, `g`, `f`。
 @code{.c}
 func_t * result = func_add_eval(f);
 @endcode
 @see func_is_add(), func_flatten(), func_add_args(), func_add_args_collect(), func_a_rm_op()
 @endif
 */
func_t *func_add_eval(func_t *f)
{
  func_t *g;
  if(!func_is_add(f)){ FUNC_ERROR_ARG1("func_add_eval",f); }
  f=func_flatten(f,__func_add);
  func_add_args(f,func_is_complex,func_is_number);
  func_add_args(f,func_is_real,func_is_number);
  func_add_args(f,func_in_bigint,func_in_bigint);
  func_add_args_collect(f,func_in_complex);
  func_add_args_collect(f,func_is_number);
  func_a_rm_op(f,func_is_zero);
  func_args_sort(f);
  func_args_reverse(f);
  if     (func_asize(f)<=0){ f=func_del(f); return func_zero(); }
  else if(func_asize(f)==1){ g=func_pow(FR(func_aget(f,0)),func_bigint_int(func_power(f),1)); f=func_del(f); return g; }
  else                     { return f; }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = func_add(f1, f2);
 @endcode
 @see func_is_zero(), func_del(), func_in_bigint(), func_in_real(), func_in_complex()
 @else
 @brief `f1 + f2` を計算（和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = func_add(f1, f2);
 @endcode
 @see func_is_zero(), func_del(), func_in_bigint(), func_in_real(), func_in_complex()
 @endif
 */
func_t *func_add(func_t *f1, func_t *f2)
{
  if     (f1==NULL || f2==NULL)                      { FUNC_ERROR_ARG2("func_add",f1,f2); }
  else if(func_is_zero(f1))                          { f1=func_del(f1); return f2; }
  else if(func_is_zero(f2))                          { f2=func_del(f2); return f1; }
  else if(func_in_bigint(f1)  && func_in_bigint(f2)) { return func_bigint_add(f1,f2); }
  else if(func_in_real(f1)    && func_in_real(f2))   { return func_real_add(f1,f2); }
  else if(func_in_complex(f1) && func_in_complex(f2)){ return func_complex_add(f1,f2); }
  else if(func_is_real(f1)    && func_is_number(f2)) { return func_add(f1,func_evalf(f2)); }
  else if(func_is_complex(f1) && func_is_number(f2)) { return func_add(f1,func_evalf(f2)); }
  else if(func_is_number(f1)  && func_is_real(f2))   { return func_add(func_evalf(f1),f2); }
  else if(func_is_number(f1)  && func_is_complex(f2)){ return func_add(func_evalf(f1),f2); }
  else if(func_in_vec(f1)     && func_in_vec(f2))    { return func_vec_add(f1,f2); }
  else if(func_in_mat(f1)     && func_in_mat(f2))    { return func_mat_add(f1,f2); }
  else                                               { return func_add_eval(func_arg2_new(__func_add,f1,f2)); }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Construct add.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_add_new(n);
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 和を生成。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_add_new(n);
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_add_new(int n)
{
  func_t *f=NULL;
  f=func_new(__func_add);
  func_a_resize(f,n);
  return f;
}


//EOF
