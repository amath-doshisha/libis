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
#include"is_rvec.h"

#define FR(F) func_retain(F)

////////////////////////////////////////////////

static char *__func_nan="nan";

/**
 @if en
 @brief Test for nan.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_nan)`.
 @code{.c}
 int result = func_is_nan(f);
 @endcode
 @see func_number.c
 @else
 @brief 非数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_nan)`。
 @code{.c}
 int result = func_is_nan(f);
 @endcode
 @see func_number.c
 @endif
 */
int func_is_nan(func_t *f)
{
  return func_is(f,__func_nan);
}

/**
 @if en
 @brief Symbolic expressions: nan.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_nan)`.
 @code{.c}
 func_t * result = func_nan();
 @endcode
 @see func_number.c
 @else
 @brief 数式処理の非数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_nan)`。
 @code{.c}
 func_t * result = func_nan();
 @endcode
 @see func_number.c
 @endif
 */
func_t *func_nan()
{
  return func_new(__func_nan);
}

/**
 @if en
 @brief Build the operator descriptor for nan.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_NAN`, `print = func_nan_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_nan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief nan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_NAN`, `print = func_nan_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_nan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_nan_new(void)
{
  func_t *f=func_builtin_new(__func_nan);
  func_builtin_p(f)->order=FUNC_ORDER_NAN;
  func_builtin_p(f)->print=func_nan_print;
  return f;
}

/**
 @if en
 @brief Print the nan representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_nan_print(f);
 @endcode
 @see func_is_nan()
 @else
 @brief 非数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_nan_print(f);
 @endcode
 @see func_is_nan()
 @endif
 */
void func_nan_print(func_t *f)
{
  if(!func_is_nan(f)){ FUNC_ERROR_ARG1("func_nan_print",f); }
  printf("%s",__func_nan);
}

/**
 @if en
 @brief Parse nan syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_nan_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_nan()
 @else
 @brief 非数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_nan_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_nan()
 @endif
 */
func_t *func_nan_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1 && str_match(func_strings_at(f,0),"^nan$",NULL,NULL)){
    g=func_nan();
    f=func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_inf="inf";

/**
 @if en
 @brief Test for inf.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_inf)`.
 @code{.c}
 int result = func_is_inf(f);
 @endcode
 @see func_number.c
 @else
 @brief 無限大かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_inf)`。
 @code{.c}
 int result = func_is_inf(f);
 @endcode
 @see func_number.c
 @endif
 */
int func_is_inf(func_t *f)
{
  return func_is(f,__func_inf);
}

/**
 @if en
 @brief Symbolic expressions: inf.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_inf)`.
 @code{.c}
 func_t * result = func_inf();
 @endcode
 @see func_number.c
 @else
 @brief 数式処理の無限大。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_inf)`。
 @code{.c}
 func_t * result = func_inf();
 @endcode
 @see func_number.c
 @endif
 */
func_t *func_inf()
{
  return func_new(__func_inf);
}

/**
 @if en
 @brief Build the operator descriptor for inf.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_INF`, `print = func_inf_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_inf_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief inf の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_INF`, `print = func_inf_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_inf_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_inf_new(void)
{
  func_t *f=func_builtin_new(__func_inf);
  func_builtin_p(f)->order=FUNC_ORDER_INF;
  func_builtin_p(f)->print=func_inf_print;
  return f;
}

/**
 @if en
 @brief Print the inf representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_inf_print(f);
 @endcode
 @see func_is_inf()
 @else
 @brief 無限大を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_inf_print(f);
 @endcode
 @see func_is_inf()
 @endif
 */
void func_inf_print(func_t *f)
{
  if(!func_is_inf(f)){ FUNC_ERROR_ARG1("func_inf_print",f); }
  printf("%s",__func_inf);
}

/**
 @if en
 @brief Parse inf syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_inf_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_inf()
 @else
 @brief 無限大の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_inf_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_inf()
 @endif
 */
func_t *func_inf_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1 && str_match(func_strings_at(f,0),"^inf$",NULL,NULL)){
    g=func_inf();
    f=func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_zero="0";

/**
 @if en
 @brief Symbolic expressions: zero.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_zero)`.
 @code{.c}
 func_t * result = func_zero();
 @endcode
 @see func_number.c
 @else
 @brief 数式処理のゼロ。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_zero)`。
 @code{.c}
 func_t * result = func_zero();
 @endcode
 @see func_number.c
 @endif
 */
func_t *func_zero(void)
{
  return func_new(__func_zero);
}

/**
 @if en
 @brief Test for zero.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_zero)`.
 @code{.c}
 int result = func_is_zero(f);
 @endcode
 @see func_number.c
 @else
 @brief ゼロかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_zero)`。
 @code{.c}
 int result = func_is_zero(f);
 @endcode
 @see func_number.c
 @endif
 */
int func_is_zero(func_t *f)
{
  return func_is(f,__func_zero);
}

/**
 @if en
 @brief Build the operator descriptor for zero.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ZERO`, `type = FUNC_SCALAR`, `print = func_zero_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_zero_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief zero の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ZERO`, `type = FUNC_SCALAR`, `print = func_zero_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_zero_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_zero_new(void){
  func_t *f=func_builtin_new(__func_zero);
  func_builtin_p(f)->order=FUNC_ORDER_ZERO;
  func_builtin_p(f)->type=FUNC_SCALAR;
  func_builtin_p(f)->print=func_zero_print;
  return f;
}

/**
 @if en
 @brief Print the zero representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_zero_print(f);
 @endcode
 @see func_is_zero()
 @else
 @brief ゼロを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_zero_print(f);
 @endcode
 @see func_is_zero()
 @endif
 */
void func_zero_print(func_t *f)
{
  if(!func_is_zero(f)){ FUNC_ERROR_ARG1("func_zero_print",f); }
  printf("%s",__func_zero);
}

/**
 @if en
 @brief Parse zero syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_zero_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_zero()
 @else
 @brief ゼロの構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_zero_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_zero()
 @endif
 */
func_t *func_zero_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1 && str_match(func_strings_at(f,0),"^0$",NULL,NULL)){
    g=func_zero();
    f=func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_one="1";

/**
 @if en
 @brief Symbolic expressions: one.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_one)`.
 @code{.c}
 func_t * result = func_one();
 @endcode
 @see func_number.c
 @else
 @brief 数式処理の定数1。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_one)`。
 @code{.c}
 func_t * result = func_one();
 @endcode
 @see func_number.c
 @endif
 */
func_t *func_one(void)
{
  return func_new(__func_one);
}

/**
 @if en
 @brief Test for one.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_one)`.
 @code{.c}
 int result = func_is_one(f);
 @endcode
 @see func_number.c
 @else
 @brief 定数1かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_one)`。
 @code{.c}
 int result = func_is_one(f);
 @endcode
 @see func_number.c
 @endif
 */
int func_is_one(func_t *f)
{
  return func_is(f,__func_one);
}

/**
 @if en
 @brief Build the operator descriptor for one.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `type = FUNC_SCALAR`, `order = FUNC_ORDER_ONE`, `print = func_one_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_one_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief one の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `type = FUNC_SCALAR`, `order = FUNC_ORDER_ONE`, `print = func_one_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_one_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_one_new(void){
  func_t *f=func_builtin_new(__func_one);
  func_builtin_p(f)->type=FUNC_SCALAR;
  func_builtin_p(f)->order=FUNC_ORDER_ONE;
  func_builtin_p(f)->print=func_one_print;
  return f;
}

/**
 @if en
 @brief Print the one representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_one_print(f);
 @endcode
 @see func_is_one()
 @else
 @brief 定数1を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_one_print(f);
 @endcode
 @see func_is_one()
 @endif
 */
void func_one_print(func_t *f)
{
  if(!func_is_one(f)){ FUNC_ERROR_ARG1("func_one_print",f); }
  printf("%s",__func_one);
}

/**
 @if en
 @brief Parse one syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_one_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_one()
 @else
 @brief 定数1の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_one_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_one()
 @endif
 */
func_t *func_one_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1 && str_match(func_strings_at(f,0),"^1$",NULL,NULL)){
    g=func_one();
    f=func_del(f);
  }else{ g=f; }
  return g;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify evalf.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_evalf_eval(g);
 @endcode
 @see func_is(), func_asize(), func_evalf(), func_aget(), func_del()
 @else
 @brief 数値評価を評価・簡約。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_evalf_eval(g);
 @endcode
 @see func_is(), func_asize(), func_evalf(), func_aget(), func_del()
 @endif
 */
func_t *func_evalf_eval(func_t *g)
{
  func_t *f=NULL;
  if(!func_is(g,"evalf") || func_asize(g)!=1){ FUNC_ERROR_ARG1("func_evalf_eval",g); }
  f=func_evalf(FR(func_aget(g,0)));
  g=func_del(g);
  return f;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: evalf.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `g`.
 @code{.c}
 func_t * result = func_evalf(f);
 @endcode
 @see func_is_real(), func_is_complex(), func_is_var(), func_is_rvec(), func_is_cvec()
 @else
 @brief 数式処理の数値評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_evalf(f);
 @endcode
 @see func_is_real(), func_is_complex(), func_is_var(), func_is_rvec(), func_is_cvec()
 @endif
 */
func_t *func_evalf(func_t *f)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("func_evalf",f); }
  if     (func_is_real(f))   { g=FR(f); }
  else if(func_is_complex(f)){ g=FR(f); }
  else if(func_is_var(f))    { g=FR(f); }
  else if(func_is_rvec(f))   { g=FR(f); }
  else if(func_is_cvec(f))   { g=FR(f); }
  else if(func_is_rmat(f))   { g=FR(f); }
  else if(func_is_cmat(f))   { g=FR(f); }
  if(g==NULL){ g=func_real_cast(FR(f)); }
  if(g==NULL){ g=func_complex_cast(FR(f)); }
  if(g==NULL){
    g=func_clone(FR(f));
    for(i=0; i<func_asize(f); i++){ func_aset(g,i,func_evalf(FR(f->a[i]))); }
    eval=func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  if     (func_is_zero(g)){ g=func_real_cast(g); }
  else if(func_is_one(g)) { g=func_real_cast(g); }
  f=func_del(f);
  return g;
}

/**
 @if en
 @brief Test for number.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_number(f);
 @endcode
 @see func_in_complex(), func_find_type(), func_asize()
 @else
 @brief 数値かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_number(f);
 @endcode
 @see func_in_complex(), func_find_type(), func_asize()
 @endif
 */
int func_is_number(func_t *f)
{
  int i;
  if(f==NULL)                          { return 0; }
  if(func_in_complex(f))               { return 1; }
  if(func_find_type(f)==FUNC_SCALAR)   { return 1; }
  if(func_find_type(f)==FUNC_SCALAR_NO){ return 0; }
  if(func_find_type(f)==FUNC_COMMAND)  { return 0; }
  if(func_find_type(f)==FUNC_SCALAR_DEPEND){
    for(i=0; i<func_asize(f); i++){
      if(!func_is_number(f->a[i])){ return 0; }
    }
    return 1;
  }
  return 0;
}

/**
 @if en
 @brief Compare number operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_bigint_cmp(f,g)`, `func_real_cmp(f,g)`, `func_complex_cmp(f,g)`, `value`.
 @code{.c}
 int result = func_number_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_in_complex(), func_is_number(), func_evalf()
 @else
 @brief 数値を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_bigint_cmp(f,g)`, `func_real_cmp(f,g)`, `func_complex_cmp(f,g)`, `value`。
 @code{.c}
 int result = func_number_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_in_complex(), func_is_number(), func_evalf()
 @endif
 */
int func_number_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *f1=NULL,*g1=NULL;
  if     (func_in_bigint(f)  && func_in_bigint(g)) { return func_bigint_cmp(f,g); }
  else if(func_in_real(f)    && func_in_real(g))   { return func_real_cmp(f,g); }
  else if(func_in_complex(f) && func_in_complex(g)){ return func_complex_cmp(f,g); }
  else if(func_is_number(f) && func_is_number(g)){
    f1=func_evalf(FR(f));
    g1=func_evalf(FR(g));
    if     (func_is_real(f1)    && func_is_real(g1))    { value=cmp_rr   (func_real_p(f1),   func_real_p(g1)); }
    else if(func_is_real(f1)    && func_is_complex(g1)) { value=cmp_rc(func_real_p(f1),   func_complex_p(g1)); }
    else if(func_is_complex(f1) && func_is_real(g1))    { value=cmp_cr(func_complex_p(f1),func_real_p(g1)); }
    else if(func_is_complex(f1) && func_is_complex(g1)) { value=cmp_cc   (func_complex_p(f1),func_complex_p(g1)); }
    else{ FUNC_ERROR_ARG2("func_complex_cmp",f1,g1); }
    f1=func_del(f1);
    g1=func_del(g1);
    return value;
  }
  else{ FUNC_ERROR_ARG2("func_number_cmp",f,g); }
}

////////////////////////////////////////////////////////////////

//$BDj?t9`(Ba$B$r0z$-=P$9(B x^2+x+a
/**
 @if en
 @brief Symbolic expressions: number pull.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `a`.
 @code{.c}
 func_t * result = func_number_pull(f);
 @endcode
 @see func_zero(), func_is_poly(), func_is_mono(), func_asize(), func_is_number()
 @else
 @brief 数式処理の数値・取り出し。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `a`。
 @code{.c}
 func_t * result = func_number_pull(f);
 @endcode
 @see func_zero(), func_is_poly(), func_is_mono(), func_asize(), func_is_number()
 @endif
 */
func_t *func_number_pull(func_t *f)
{
  int i;
  func_t *a=func_zero();
  if(func_is_poly(f) && !func_is_mono(f)){
    for(i=0; i<func_asize(f); i++){
      if(func_is_number(f->a[i])) a=func_add(a,FR(f->a[i]));
    }
  }
  f=func_del(f);
  return a; 
}


//EOF
