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

#define FR(F) libis_func_retain(F)

////////////////////////////////////////////////

static char *__func_nan="nan";

/**
 @if en
 @brief Test whether f is the symbolic constant `nan`.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_nan(f);
 @endcode
 @see func_number.c
 @else
 @brief f が記号定数 `nan` のノードかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_nan(f);
 @endcode
 @see func_number.c
 @endif
 */
int libis_func_is_nan(func_t *f)
{
  return libis_func_is(f,__func_nan);
}

/**
 @if en
 @brief Create the symbolic NaN constant.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_nan();
 @endcode
 @see func_number.c
 @else
 @brief 非数 NaN を表す定数を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_nan();
 @endcode
 @see func_number.c
 @endif
 */
func_t *libis_func_nan(void)
{
  return libis_func_new(__func_nan);
}

/**
 @if en
 @brief Build the operator descriptor for nan.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_NAN`, `print = libis_func_nan_print`.
 @code{.c}
 func_t * result = libis_func_op_nan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief nan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_NAN`, `print = libis_func_nan_print`。
 @code{.c}
 func_t * result = libis_func_op_nan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_nan_new(void)
{
  func_t *f=libis_func_builtin_new(__func_nan);
  libis_func_builtin_p(f)->order=FUNC_ORDER_NAN;
  libis_func_builtin_p(f)->print=libis_func_nan_print;
  return f;
}

/**
 @if en
 @brief Print the nan representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_nan_print(f);
 @endcode
 @see libis_func_is_nan()
 @else
 @brief 非数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_nan_print(f);
 @endcode
 @see libis_func_is_nan()
 @endif
 */
void libis_func_nan_print(func_t *f)
{
  if(!libis_func_is_nan(f)){ FUNC_ERROR_ARG1("libis_func_nan_print",f); }
  printf("%s",__func_nan);
}

/**
 @if en
 @brief Recognize `nan` in a single-entry string list. Return f unchanged otherwise.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_nan_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_nan()
 @else
 @brief 要素数 1 の文字列リストから `nan` を認識する。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_nan_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_nan()
 @endif
 */
func_t *libis_func_nan_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1 && libis_str_match(libis_func_strings_at(f,0),"^nan$",NULL,NULL)){
    g=libis_func_nan();
    f=libis_func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_inf="inf";

/**
 @if en
 @brief Test whether f is the symbolic constant `inf`.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_inf(f);
 @endcode
 @see func_number.c
 @else
 @brief f が記号定数 `inf` のノードかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_inf(f);
 @endcode
 @see func_number.c
 @endif
 */
int libis_func_is_inf(func_t *f)
{
  return libis_func_is(f,__func_inf);
}

/**
 @if en
 @brief Create the symbolic infinity constant.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_inf();
 @endcode
 @see func_number.c
 @else
 @brief 無限大を表す定数を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_inf();
 @endcode
 @see func_number.c
 @endif
 */
func_t *libis_func_inf(void)
{
  return libis_func_new(__func_inf);
}

/**
 @if en
 @brief Build the operator descriptor for inf.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_INF`, `print = libis_func_inf_print`.
 @code{.c}
 func_t * result = libis_func_op_inf_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief inf の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_INF`, `print = libis_func_inf_print`。
 @code{.c}
 func_t * result = libis_func_op_inf_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_inf_new(void)
{
  func_t *f=libis_func_builtin_new(__func_inf);
  libis_func_builtin_p(f)->order=FUNC_ORDER_INF;
  libis_func_builtin_p(f)->print=libis_func_inf_print;
  return f;
}

/**
 @if en
 @brief Print the inf representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_inf_print(f);
 @endcode
 @see libis_func_is_inf()
 @else
 @brief 無限大を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_inf_print(f);
 @endcode
 @see libis_func_is_inf()
 @endif
 */
void libis_func_inf_print(func_t *f)
{
  if(!libis_func_is_inf(f)){ FUNC_ERROR_ARG1("libis_func_inf_print",f); }
  printf("%s",__func_inf);
}

/**
 @if en
 @brief Recognize `inf` in a single-entry string list. Return f unchanged otherwise.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_inf_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_inf()
 @else
 @brief 要素数 1 の文字列リストから `inf` を認識する。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_inf_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_inf()
 @endif
 */
func_t *libis_func_inf_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1 && libis_str_match(libis_func_strings_at(f,0),"^inf$",NULL,NULL)){
    g=libis_func_inf();
    f=libis_func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_zero="0";

/**
 @if en
 @brief Create the symbolic constant zero.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_zero();
 @endcode
 @see func_number.c
 @else
 @brief 定数 0 を表す式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_zero();
 @endcode
 @see func_number.c
 @endif
 */
func_t *libis_func_zero(void)
{
  return libis_func_new(__func_zero);
}

/**
 @if en
 @brief Test whether f is the symbolic constant `0`.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_zero(f);
 @endcode
 @see func_number.c
 @else
 @brief f が記号定数 `0` のノードかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_zero(f);
 @endcode
 @see func_number.c
 @endif
 */
int libis_func_is_zero(func_t *f)
{
  return libis_func_is(f,__func_zero);
}

/**
 @if en
 @brief Build the operator descriptor for zero.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ZERO`, `type = FUNC_SCALAR`, `print = libis_func_zero_print`.
 @code{.c}
 func_t * result = libis_func_op_zero_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief zero の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ZERO`, `type = FUNC_SCALAR`, `print = libis_func_zero_print`。
 @code{.c}
 func_t * result = libis_func_op_zero_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_zero_new(void){
  func_t *f=libis_func_builtin_new(__func_zero);
  libis_func_builtin_p(f)->order=FUNC_ORDER_ZERO;
  libis_func_builtin_p(f)->type=FUNC_SCALAR;
  libis_func_builtin_p(f)->print=libis_func_zero_print;
  return f;
}

/**
 @if en
 @brief Print the zero representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_zero_print(f);
 @endcode
 @see libis_func_is_zero()
 @else
 @brief ゼロを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_zero_print(f);
 @endcode
 @see libis_func_is_zero()
 @endif
 */
void libis_func_zero_print(func_t *f)
{
  if(!libis_func_is_zero(f)){ FUNC_ERROR_ARG1("libis_func_zero_print",f); }
  printf("%s",__func_zero);
}

/**
 @if en
 @brief Recognize `0` in a single-entry string list. Return f unchanged otherwise.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_zero_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_zero()
 @else
 @brief 要素数 1 の文字列リストから `0` を認識する。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_zero_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_zero()
 @endif
 */
func_t *libis_func_zero_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1 && libis_str_match(libis_func_strings_at(f,0),"^0$",NULL,NULL)){
    g=libis_func_zero();
    f=libis_func_del(f);
  }else{ g=f; }
  return g;
}

////////////////////////////////////////////////

static char *__func_one="1";

/**
 @if en
 @brief Create the symbolic constant one.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_one();
 @endcode
 @see func_number.c
 @else
 @brief 定数 1 を表す式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_one();
 @endcode
 @see func_number.c
 @endif
 */
func_t *libis_func_one(void)
{
  return libis_func_new(__func_one);
}

/**
 @if en
 @brief Test whether f is the symbolic constant `1`.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_one(f);
 @endcode
 @see func_number.c
 @else
 @brief f が記号定数 `1` のノードかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_one(f);
 @endcode
 @see func_number.c
 @endif
 */
int libis_func_is_one(func_t *f)
{
  return libis_func_is(f,__func_one);
}

/**
 @if en
 @brief Build the operator descriptor for one.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `type = FUNC_SCALAR`, `order = FUNC_ORDER_ONE`, `print = libis_func_one_print`.
 @code{.c}
 func_t * result = libis_func_op_one_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief one の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `type = FUNC_SCALAR`, `order = FUNC_ORDER_ONE`, `print = libis_func_one_print`。
 @code{.c}
 func_t * result = libis_func_op_one_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_one_new(void){
  func_t *f=libis_func_builtin_new(__func_one);
  libis_func_builtin_p(f)->type=FUNC_SCALAR;
  libis_func_builtin_p(f)->order=FUNC_ORDER_ONE;
  libis_func_builtin_p(f)->print=libis_func_one_print;
  return f;
}

/**
 @if en
 @brief Print the one representation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_one_print(f);
 @endcode
 @see libis_func_is_one()
 @else
 @brief 定数1を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_one_print(f);
 @endcode
 @see libis_func_is_one()
 @endif
 */
void libis_func_one_print(func_t *f)
{
  if(!libis_func_is_one(f)){ FUNC_ERROR_ARG1("libis_func_one_print",f); }
  printf("%s",__func_one);
}

/**
 @if en
 @brief Recognize `1` in a single-entry string list. Return f unchanged otherwise.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_one_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_one()
 @else
 @brief 要素数 1 の文字列リストから `1` を認識する。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_one_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_one()
 @endif
 */
func_t *libis_func_one_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1 && libis_str_match(libis_func_strings_at(f,0),"^1$",NULL,NULL)){
    g=libis_func_one();
    f=libis_func_del(f);
  }else{ g=f; }
  return g;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Numerically evaluate the sole argument of evalf.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_evalf_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_evalf(), libis_func_aget(), libis_func_del()
 @else
 @brief evalf 式の唯一の引数を数値評価する。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_evalf_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_evalf(), libis_func_aget(), libis_func_del()
 @endif
 */
func_t *libis_func_evalf_eval(func_t *g)
{
  func_t *f=NULL;
  if(!libis_func_is(g,"evalf") || libis_func_asize(g)!=1){ FUNC_ERROR_ARG1("libis_func_evalf_eval",g); }
  f=libis_func_evalf(FR(libis_func_aget(g,0)));
  g=libis_func_del(g);
  return f;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the expression numerically where possible.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_evalf(f);
 @endcode
 @see libis_func_is_real(), libis_func_is_complex(), libis_func_is_var(), libis_func_is_rvec(), libis_func_is_cvec()
 @else
 @brief 式のうち数値化できる部分を評価する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_evalf(f);
 @endcode
 @see libis_func_is_real(), libis_func_is_complex(), libis_func_is_var(), libis_func_is_rvec(), libis_func_is_cvec()
 @endif
 */
func_t *libis_func_evalf(func_t *f)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("libis_func_evalf",f); }
  if     (libis_func_is_real(f))   { g=FR(f); }
  else if(libis_func_is_complex(f)){ g=FR(f); }
  else if(libis_func_is_var(f))    { g=FR(f); }
  else if(libis_func_is_rvec(f))   { g=FR(f); }
  else if(libis_func_is_cvec(f))   { g=FR(f); }
  else if(libis_func_is_rmat(f))   { g=FR(f); }
  else if(libis_func_is_cmat(f))   { g=FR(f); }
  if(g==NULL){ g=libis_func_real_cast(FR(f)); }
  if(g==NULL){ g=libis_func_complex_cast(FR(f)); }
  if(g==NULL){
    g=libis_func_clone(FR(f));
    for(i=0; i<libis_func_asize(f); i++){ libis_func_aset(g,i,libis_func_evalf(FR(f->a[i]))); }
    eval=libis_func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  if     (libis_func_is_zero(g)){ g=libis_func_real_cast(g); }
  else if(libis_func_is_one(g)) { g=libis_func_real_cast(g); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Test whether f is numeric using its scalar classification and, for dependent operators, all of its arguments.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_number(f);
 @endcode
 @see libis_func_in_complex(), libis_func_find_type(), libis_func_asize()
 @else
 @brief スカラーの分類に基づいて f が数値かを判定する。引数に依存する演算子では全引数を調べる。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_number(f);
 @endcode
 @see libis_func_in_complex(), libis_func_find_type(), libis_func_asize()
 @endif
 */
int libis_func_is_number(func_t *f)
{
  int i;
  if(f==NULL)                          { return 0; }
  if(libis_func_in_complex(f))               { return 1; }
  if(libis_func_find_type(f)==FUNC_SCALAR)   { return 1; }
  if(libis_func_find_type(f)==FUNC_SCALAR_NO){ return 0; }
  if(libis_func_find_type(f)==FUNC_COMMAND)  { return 0; }
  if(libis_func_find_type(f)==FUNC_SCALAR_DEPEND){
    for(i=0; i<libis_func_asize(f); i++){
      if(!libis_func_is_number(f->a[i])){ return 0; }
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
 @return Signed comparison of the operands, using numerical evaluation when necessary.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 int result = libis_func_number_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_is_number(), libis_func_evalf()
 @else
 @brief 数値を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 必要に応じて数値評価し、比較した結果を負、0、正の値で返す。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 int result = libis_func_number_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_is_number(), libis_func_evalf()
 @endif
 */
int libis_func_number_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *f1=NULL,*g1=NULL;
  if     (libis_func_in_bigint(f)  && libis_func_in_bigint(g)) { return libis_func_bigint_cmp(f,g); }
  else if(libis_func_in_real(f)    && libis_func_in_real(g))   { return libis_func_real_cmp(f,g); }
  else if(libis_func_in_complex(f) && libis_func_in_complex(g)){ return libis_func_complex_cmp(f,g); }
  else if(libis_func_is_number(f) && libis_func_is_number(g)){
    f1=libis_func_evalf(FR(f));
    g1=libis_func_evalf(FR(g));
    if     (libis_func_is_real(f1)    && libis_func_is_real(g1))    { value=libis_cmp_rr   (libis_func_real_p(f1),   libis_func_real_p(g1)); }
    else if(libis_func_is_real(f1)    && libis_func_is_complex(g1)) { value=libis_cmp_rc(libis_func_real_p(f1),   libis_func_complex_p(g1)); }
    else if(libis_func_is_complex(f1) && libis_func_is_real(g1))    { value=libis_cmp_cr(libis_func_complex_p(f1),libis_func_real_p(g1)); }
    else if(libis_func_is_complex(f1) && libis_func_is_complex(g1)) { value=libis_cmp_cc   (libis_func_complex_p(f1),libis_func_complex_p(g1)); }
    else{ FUNC_ERROR_ARG2("libis_func_number_cmp",f1,g1); }
    f1=libis_func_del(f1);
    g1=libis_func_del(g1);
    return value;
  }
  else{ FUNC_ERROR_ARG2("libis_func_number_cmp",f,g); }
}

////////////////////////////////////////////////////////////////

//$BDj?t9`(Ba$B$r0z$-=P$9(B x^2+x+a
/**
 @if en
 @brief Extract the constant term, including a standalone number.
 @param[in] f Transfer one owned reference.
 @return Owned constant term, or zero for a non-polynomial or missing constant term. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_number_pull(f);
 @endcode
 @see libis_func_zero(), libis_func_is_poly(), libis_func_is_mono(), libis_func_asize(), libis_func_is_number()
 @else
 @brief 数のみの式も含め、多項式の定数項を取り出す。
 @param[in] f 所有する参照を一つ渡す。
 @return 定数項を返す。多項式でない場合や定数項がない場合は 0。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_number_pull(f);
 @endcode
 @see libis_func_zero(), libis_func_is_poly(), libis_func_is_mono(), libis_func_asize(), libis_func_is_number()
 @endif
 */
func_t *libis_func_number_pull(func_t *f)
{
  int i;
  if(libis_func_is_number(f)) return f;
  func_t *a=libis_func_zero();
  if(libis_func_is_poly(f) && !libis_func_is_mono(f)){
    for(i=0; i<libis_func_asize(f); i++){
      if(libis_func_is_number(f->a[i])) a=libis_func_add(a,FR(f->a[i]));
    }
  }
  f=libis_func_del(f);
  return a; 
}


//EOF
