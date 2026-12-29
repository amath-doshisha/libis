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
 @brief Parse mul syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_mul_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 積の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_mul_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_mul_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"%*",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"*",BLK0,BLK1,SPC);
      if(strings_size(a)>0){
	g=func_mul_new(strings_size(a));
	for(i=0; i<func_asize(g); i++){
	  func_aset(g,i,func_script(strings_at(a,i)));
	}
	g=func_mul_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}



/////////////////////////////////////

static char *__func_mul="mul";

///////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for mul.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_MUL`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_mul_eval`, `print = func_mul_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_mul_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief mul の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_MUL`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_mul_eval`, `print = func_mul_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_mul_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_mul_new(void)
{
  func_t *f=func_builtin_new(__func_mul);
  func_builtin_p(f)->order=FUNC_ORDER_MUL;
  func_builtin_p(f)->amax=FUNC_NOLIMIT;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_mul_eval;
  func_builtin_p(f)->print=func_mul_print;
  return f;
}

///////////////////////////////////

/**
 @if en
 @brief Print the mul representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_mul_print(f);
 @endcode
 @see func_power(), func_asize(), func_is_one(), func_aget(), func_is_bigint()
 @else
 @brief 積を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_mul_print(f);
 @endcode
 @see func_power(), func_asize(), func_is_one(), func_aget(), func_is_bigint()
 @endif
 */
void func_mul_print(func_t *f)
{
  int i;
  if(func_power(f)!=1) printf("(");
  for(i=0; i<func_asize(f); i++){
    if(func_is_one(func_aget(f,i))){} // do nothing
    else if(i==0 && func_is_bigint(func_aget(f,i)) && bigint_is_neg_one(func_bigint_p(func_aget(f,i)))){ printf("-"); }
    else{
      if(func_is_add(func_aget(f,i)) && func_power(func_aget(f,i))==1) printf("(");
      if(func_is_mul(func_aget(f,i))) printf("(");
      func_print(func_aget(f,i));
      if(func_is_add(func_aget(f,i)) && func_power(func_aget(f,i))==1) printf(")");
      if(func_is_mul(func_aget(f,i))) printf(")");
      if(i<(func_asize(f))-1) printf("*");
    }
  }
  if(func_power(f)!=1) printf(")");
  func_print_hat(func_power(f));
}

///////////////////////////////////


/**
 @if en
 @brief Test for mul.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_mul)`.
 @code{.c}
 int result = func_is_mul(f);
 @endcode
 @see func_mul.c
 @else
 @brief 積かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_mul)`。
 @code{.c}
 int result = func_is_mul(f);
 @endcode
 @see func_mul.c
 @endif
 */
int func_is_mul(func_t *f)
{
  return func_is(f,__func_mul);
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul split pow list.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_mul_split_pow_list(f);
 @endcode
 @see func_list(), func_is(), func_aset(), func_aget(), func_has_power()
 @else
 @brief 数式処理の積・分割・べき・リスト。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_mul_split_pow_list(f);
 @endcode
 @see func_list(), func_is(), func_aset(), func_aget(), func_has_power()
 @endif
 */
func_t *func_mul_split_pow_list(func_t *f)
{
  func_t *g=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("func_mul_split_pow_list",f); }
  g=func_list(2);
  if     (func_is(f,"pow")) { func_aset(g,0,FR(func_aget(f,0))); func_aset(g,1,FR(func_aget(f,1))); }
  else if(func_has_power(f)){ func_aset(g,0,func_clone(FR(f))); func_set_power(func_aget(g,0),1); func_aset(g,1,func_bigint_int(func_power(f),1)); }
  else                      { func_aset(g,0,FR(f)); func_aset(g,1,func_one()); }
  f=func_del(f);
  return g;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul args pow.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_mul_args_pow(f);
 @endcode
 @see func_is_mul(), func_asize(), func_mul_split_pow_list(), func_aget(), func_aset()
 @else
 @brief 数式処理の積・引数列・べき。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_mul_args_pow(f);
 @endcode
 @see func_is_mul(), func_asize(), func_mul_split_pow_list(), func_aget(), func_aset()
 @endif
 */
void func_mul_args_pow(func_t *f)
{
  int i,j;
  func_t *g=NULL;
  if(!func_is_mul(f)){ FUNC_ERROR_ARG1("func_mul_args_pow",f); }  
  // convert args to split list
  for(i=0; i<func_asize(f); i++){
    g=func_mul_split_pow_list(FR(func_aget(f,i)));
    func_aset(f,i,FR(g));
    g=func_del(g);
  }
  // add a arg to same arg
  for(i=0; i<func_asize(f); i++){
    for(j=i+1; func_aget(f,i)!=NULL && j<func_asize(f); j++){
      if(func_aget(f,j)!=NULL && func_cmp(func_aget(func_aget(f,i),0),func_aget(func_aget(f,j),0))==0){
	g=func_list(2);
	func_aset(g,0,FR(func_aget(func_aget(f,i),0)));
	func_aset(g,1,func_add(FR(func_aget(func_aget(f,i),1)),FR(func_aget(func_aget(f,j),1))));
	func_aset(f,i,FR(g));
	func_adel(f,j);
	g=func_del(g);
      }
    }
  }
  // convert list to pow
  for(i=0; i<func_asize(f); i++){
    if(func_aget(f,i)!=NULL){
      g=func_pow(FR(func_aget(func_aget(f,i),0)),FR(func_aget(func_aget(f,i),1)));
      func_aset(f,i,FR(g));
      g=func_del(g);
    }
  }
  func_a_rm_null(f);
}


////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul split list.
 @param[in] f Transfer one owned reference.
 @param[in] fis Predicate callback.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_mul_split_list(f, fis);
 @endcode
 @see func_list(), func_is_mul(), func_power(), func_flatten(), func_aset()
 @else
 @brief 数式処理の積・分割・リスト。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] fis 判定用関数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_mul_split_list(f, fis);
 @endcode
 @see func_list(), func_is_mul(), func_power(), func_flatten(), func_aset()
 @endif
 */
func_t *func_mul_split_list(func_t *f, func_is_t *fis)
{
  int i;
  func_t *g=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("func_list_split_coeff",f); }
  g=func_list(2);
  if(func_is_mul(f) && func_power(f)==1){
    f=func_flatten(f,__func_mul);
    func_aset(g,0,func_clone(FR(f)));
    func_aset(g,1,func_clone(FR(f)));
    for(i=0; i<func_asize(f); i++){
      if(fis(func_aget(f,i))){ func_adel(func_aget(g,1),i); }
      else                   { func_adel(func_aget(g,0),i); }
    }
    func_aset(g,0,func_mul_eval_size(FR(func_aget(g,0))));
    func_aset(g,1,func_mul_eval_size(FR(func_aget(g,1))));
  }else if(fis(f)){
    func_aset(g,0,FR(f));
    func_aset(g,1,func_one());
  }else{
    func_aset(g,0,func_one());
    func_aset(g,1,FR(f));
  }
  f=func_del(f);
  return g;
}


///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul args.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @param[in] fin Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_mul_args(f, fis, fin);
 @endcode
 @see func_is_mul(), func_asize(), func_aget(), func_aset(), func_mul()
 @else
 @brief 数式処理の積・引数列。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @param[in] fin 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_mul_args(f, fis, fin);
 @endcode
 @see func_is_mul(), func_asize(), func_aget(), func_aset(), func_mul()
 @endif
 */
void func_mul_args(func_t *f, func_is_t *fis, func_is_t *fin)
{
  int i,j;
  if(!func_is_mul(f)){ FUNC_ERROR_ARG1("func_mul_args",f); }
  for(i=0; i<func_asize(f); i++){
    for(j=0; fis(func_aget(f,i)) && j<func_asize(f); j++){
      if(i!=j && fin(func_aget(f,j))){
        func_aset(f,i,func_mul(FR(func_aget(f,i)),FR(func_aget(f,j))));
	func_adel(f,j);
      }
    }
  }
  func_a_rm_null(f);
}

///private/////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul eval size.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_one()`, `g`, `f`.
 @code{.c}
 func_t * result = func_mul_eval_size(f);
 @endcode
 @see func_is_mul(), func_a_rm_null(), func_args_sort(), func_asize(), func_del()
 @else
 @brief 数式処理の積・評価・要素数。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_one()`, `g`, `f`。
 @code{.c}
 func_t * result = func_mul_eval_size(f);
 @endcode
 @see func_is_mul(), func_a_rm_null(), func_args_sort(), func_asize(), func_del()
 @endif
 */
func_t *func_mul_eval_size(func_t *f)
{
  func_t *g;
  if(!func_is_mul(f)){ FUNC_ERROR_ARG1("func_mul_eval_size",f); }
  func_a_rm_null(f);
  func_args_sort(f);
  if     (func_asize(f)<=0){ f=func_del(f); return func_one(); }
  else if(func_asize(f)==1){ g=func_pow(FR(func_aget(f,0)),func_bigint_int(func_power(f),1)); f=func_del(f); return g; }
  else                     { return f; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify mul.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`, `func_mul_eval_size(f)`.
 @code{.c}
 func_t * result = func_mul_eval(f);
 @endcode
 @see func_is_mul(), func_flatten(), func_mul_args(), func_mul_args_pow(), func_a_rm_op()
 @else
 @brief 積を評価・簡約。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`, `func_mul_eval_size(f)`。
 @code{.c}
 func_t * result = func_mul_eval(f);
 @endcode
 @see func_is_mul(), func_flatten(), func_mul_args(), func_mul_args_pow(), func_a_rm_op()
 @endif
 */
func_t *func_mul_eval(func_t *f)
{
  if(!func_is_mul(f)) return f;
  f=func_flatten(f,__func_mul);
  func_mul_args(f,func_is_complex,func_is_number);
  func_mul_args(f,func_is_real,func_is_number);
  func_mul_args(f,func_in_bigint,func_in_bigint);
  func_mul_args(f,func_is_var,func_is_var);
  func_mul_args_pow(f);
  func_a_rm_op(f,func_is_one);
  f=func_mul_split(f);
  return func_mul_eval_size(f);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for split mul.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `1`, `0`.
 @code{.c}
 int result = func_is_split_mul(f);
 @endcode
 @see func_is_mul(), func_power(), func_asize(), func_is_number(), func_aget()
 @else
 @brief 分割・積かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `1`, `0`。
 @code{.c}
 int result = func_is_split_mul(f);
 @endcode
 @see func_is_mul(), func_power(), func_asize(), func_is_number(), func_aget()
 @endif
 */
int func_is_split_mul(func_t *f)
{
  if(func_is_mul(f) && func_power(f)==1 &&
     func_asize(f)==2 &&
     func_is_number(func_aget(f,0)) &&
     func_is_split(func_aget(f,1))){ return 1; }
  else { return 0; }
}

/**
 @if en
 @brief Test for split.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_split(f);
 @endcode
 @see func_is_number(), func_is_mul(), func_power(), func_asize(), func_aget()
 @else
 @brief 分割かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_split(f);
 @endcode
 @see func_is_number(), func_is_mul(), func_power(), func_asize(), func_aget()
 @endif
 */
int func_is_split(func_t *f)
{
  int i;
  if     (f==NULL)          { return 0; }
  else if(func_is_number(f)){ return 0; }
  else if(!(func_is_mul(f) && func_power(f)==1)){ return 1; }
  // mul^1
  for(i=0; i<func_asize(f); i++){
    if(func_is_number(func_aget(f,i))){ return 0; }
  }
  return 1;
}

/**
 @if en
 @brief Symbolic expressions: get number part.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `NULL`, `func_aget(f,0)`, `f`.
 @code{.c}
 func_t * result = func_get_number_part(f);
 @endcode
 @see func_is_split_mul(), func_is_number(), func_is_split()
 @else
 @brief 数式処理の取得・数値・部分。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `NULL`, `func_aget(f,0)`, `f`。
 @code{.c}
 func_t * result = func_get_number_part(f);
 @endcode
 @see func_is_split_mul(), func_is_number(), func_is_split()
 @endif
 */
func_t *func_get_number_part(func_t *f)
{
  if     (f==NULL)             { return NULL; }
  else if(func_is_split_mul(f)){ return func_aget(f,0); }
  else if(func_is_number(f))   { return f; }
  else if(func_is_split(f))    { return NULL; }
  else                         { return NULL; }
}

/**
 @if en
 @brief Symbolic expressions: get split part.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `NULL`, `func_aget(f,1)`, `f`.
 @code{.c}
 func_t * result = func_get_split_part(f);
 @endcode
 @see func_is_split_mul(), func_is_number(), func_is_split()
 @else
 @brief 数式処理の取得・分割・部分。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `NULL`, `func_aget(f,1)`, `f`。
 @code{.c}
 func_t * result = func_get_split_part(f);
 @endcode
 @see func_is_split_mul(), func_is_number(), func_is_split()
 @endif
 */
func_t *func_get_split_part(func_t *f)
{
  if     (f==NULL)             { return NULL; }
  else if(func_is_split_mul(f)){ return func_aget(f,1); }
  else if(func_is_number(f))   { return NULL; }
  else if(func_is_split(f))    { return f; }
  else                         { return NULL; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul split.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`, `g`.
 @code{.c}
 func_t * result = func_mul_split(f);
 @endcode
 @see func_is_mul(), func_power(), func_is_number(), func_is_split(), func_is_split_mul()
 @else
 @brief 数式処理の積・分割。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`, `g`。
 @code{.c}
 func_t * result = func_mul_split(f);
 @endcode
 @see func_is_mul(), func_power(), func_is_number(), func_is_split(), func_is_split_mul()
 @endif
 */
func_t *func_mul_split(func_t *f)
{
  func_t *g=NULL,*h=NULL;
  if(!(func_is_mul(f) && func_power(f)==1)){ return f; }
  if(func_is_number(f))                    { return f; }
  if(func_is_split(f))                     { return f; }
  if(func_is_split_mul(f))                 { return f; }
  h=func_mul_split_list(FR(f),func_is_number);
  g=func_mul(FR(func_aget(h,0)),FR(func_aget(h,1)));
  f=func_del(f);
  h=func_del(h);
  return g;
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 * f2` (mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = func_mul(f1, f2);
 @endcode
 @see func_is_zero(), func_del(), func_is_one(), func_is_var(), func_in_bigint()
 @else
 @brief `f1 * f2` を計算（積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = func_mul(f1, f2);
 @endcode
 @see func_is_zero(), func_del(), func_is_one(), func_is_var(), func_in_bigint()
 @endif
 */
func_t *func_mul(func_t *f1, func_t *f2)
{
  if     (f1==NULL || f2==NULL)                      { FUNC_ERROR_ARG2("func_mul",f1,f2); }
  else if(func_is_zero(f1))                          { f1=func_del(f1); f2=func_del(f2); return func_zero(); }
  else if(func_is_zero(f2))                          { f1=func_del(f1); f2=func_del(f2); return func_zero(); }
  else if(func_is_one(f1))                           { f1=func_del(f1); return f2; }
  else if(func_is_one(f2))                           { f2=func_del(f2); return f1; }
  else if(func_is_var(f1)     && func_is_var(f2))    { return func_var_mul(f1,f2); }
  else if(func_in_bigint(f1)  && func_in_bigint(f2)) { return func_bigint_mul(f1,f2); }
  else if(func_in_real(f1)    && func_in_real(f2))   { return func_real_mul(f1,f2); }
  else if(func_in_complex(f1) && func_in_complex(f2)){ return func_complex_mul(f1,f2); }
  else if(func_is_real(f1)    && func_is_number(f2)) { return func_mul(f1,func_evalf(f2)); }
  else if(func_is_complex(f1) && func_is_number(f2)) { return func_mul(f1,func_evalf(f2)); }
  else if(func_is_number(f1)  && func_is_real(f2))   { return func_mul(func_evalf(f1),f2); }
  else if(func_is_number(f1)  && func_is_complex(f2)){ return func_mul(func_evalf(f1),f2); }
  else if(func_is_number(f1)  && func_is_split(f2))  { return func_arg2_new(__func_mul,f1,f2); }
  else if(func_is_number(f2)  && func_is_split(f1))  { return func_arg2_new(__func_mul,f2,f1); }
  else                                               { return func_mul_eval(func_arg2_new(__func_mul,f1,f2)); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mul pow n.
 @param[in] f Transfer one owned reference.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_mul_pow_n(f, pow);
 @endcode
 @see func_one(), func_is_split_mul(), func_get_number_part(), func_pow_n(), func_get_split_part()
 @else
 @brief 数式処理の積・べき・整数指数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_mul_pow_n(f, pow);
 @endcode
 @see func_one(), func_is_split_mul(), func_get_number_part(), func_pow_n(), func_get_split_part()
 @endif
 */
func_t *func_mul_pow_n(func_t *f, int pow)
{
  func_t *g=NULL,*c=NULL,*x=NULL;
  if(f!=NULL && pow==0){ g=func_one(); }
  else if(func_is_split_mul(f)){
    c=func_get_number_part(f);
    if(c==NULL){ c=func_one(); }else{ c=FR(c); }
    c=func_pow_n(c,pow);
    x=func_pow_n(FR(func_get_split_part(f)),pow);
    g=func_mul(FR(c),FR(x));
  }else if(func_is_mul(f)){
    g=func_clone(FR(f));
    func_set_power(g,func_power(g)*pow);
  }else{ FUNC_ERROR_ARG1("func_mul_pow_n",f); }
  c=func_del(c);
  x=func_del(x);
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Construct mul.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_mul_new(n);
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 積を生成。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_mul_new(n);
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_mul_new(int n)
{
  func_t *f=NULL;
  f=func_new(__func_mul);
  func_a_resize(f,n);
  return f;
}


//EOF
