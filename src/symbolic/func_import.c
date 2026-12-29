/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_strings.h"
#include"GeneralHashFunctions.h"

#define FR(f) func_retain(f)

///////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse set syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_set_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 設定の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_set_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_set_script(func_t *f)
{
  strings *a=NULL,*b=NULL,*vlist=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"=",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"=",BLK0,BLK1,SPC);
      if(strings_size(a)==2 && str_match(strings_at(a,0),"^%A%I*$",BLK0,BLK1)){
	g=func_set(func_def(strings_at(a,0),func_script(strings_at(a,1)),0,FUNC_NOLIMIT));
      }else if(strings_size(a)==2 && str_match(strings_at(a,0),"^%A%I*(%m*)$",BLK0,BLK1)){
	b=strings_split_mask(strings_at(a,0),BLK0,BLK1,SPC);
	if(strings_size(b)==1){
	  g=func_set(func_def(strings_at(b,0),func_script(strings_at(a,1)),0,0));
	}else if(strings_size(b)>1){
	  vlist=strings_split(strings_at(b,1),",",BLK0,BLK1,SPC);
	  func_scope_begin(func_strings_strings(vlist));
	  g=func_set(func_def(strings_at(b,0),func_eval(func_script(strings_at(a,1))),strings_size(vlist),strings_size(vlist)));
	  func_scope_end();
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  b=strings_del(b);
  vlist=strings_del(vlist);
  return g;
}

/**
 @if en
 @brief Build the operator descriptor for set.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_set_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_set_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief set の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_set_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_set_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_set_new(void)
{
  func_t *f=func_builtin_new("set");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_COMMAND;
  func_builtin_p(f)->eval=func_set_eval;
  return f;
}

/**
 @if en
 @brief Symbolic expressions: set.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_set(f);
 @endcode
 @see func_init()
 @else
 @brief 数式処理の設定。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_set(f);
 @endcode
 @see func_init()
 @endif
 */
func_t *func_set(func_t *f)
{
  func_init();
  return func_arg1_new("set",f);
}

/**
 @if en
 @brief Evaluate or simplify set.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_set_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_set(), func_aget()
 @else
 @brief 設定を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_set_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_set(), func_aget()
 @endif
 */
func_t *func_set_eval(func_t *f)
{
  func_init();
  if(f==NULL || !func_is(f,"set") || func_asize(f)!=1){ FUNC_ERROR_ARG1("func_set_eval",f); }
  func_scope_set(0,FR(func_aget(f,0)));
  f=func_del(f);
  return f;
}

////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for end.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `type = FUNC_COMMAND`, `eval = func_end_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_end_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief end の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `type = FUNC_COMMAND`, `eval = func_end_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_end_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_end_new(void)
{
  func_t *f=func_builtin_new("end");
  func_builtin_p(f)->type=FUNC_COMMAND;
  func_builtin_p(f)->eval=func_end_eval;
  return f;
}

/**
 @if en
 @brief Symbolic expressions: end.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_end(f);
 @endcode
 @see func_init()
 @else
 @brief 数式処理の終了。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_end(f);
 @endcode
 @see func_init()
 @endif
 */
func_t *func_end(func_t *f)
{
  func_init();
  return func_arg1_new("end",f);
}

/**
 @if en
 @brief Evaluate or simplify end.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `NULL`.
 @code{.c}
 func_t * result = func_end_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_end(), func_del()
 @else
 @brief 終了を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `NULL`。
 @code{.c}
 func_t * result = func_end_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_end(), func_del()
 @endif
 */
func_t *func_end_eval(func_t *f)
{
  func_init();
  if(f==NULL || !func_is(f,"end") || func_asize(f)!=0){ FUNC_ERROR_ARG1("func_end_eval",f); }
  func_scope_end();
  f=func_del(f);
  return NULL;
}

///////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for begin.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 0`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_begin_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_begin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief begin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 0`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_begin_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_begin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_begin_new(void)
{
  func_t *f=func_builtin_new("begin");
  func_builtin_p(f)->amin=0;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_COMMAND;
  func_builtin_p(f)->eval=func_begin_eval;
  return f;
}

/**
 @if en
 @brief Symbolic expressions: begin.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_begin(f);
 @endcode
 @see func_init()
 @else
 @brief 数式処理の開始。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_begin(f);
 @endcode
 @see func_init()
 @endif
 */
func_t *func_begin(func_t *f)
{
  func_init();
  return func_arg1_new("begin",f);
}

/**
 @if en
 @brief Evaluate or simplify begin.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_begin_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_begin(), func_del()
 @else
 @brief 開始を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_begin_eval(f);
 @endcode
 @see func_init(), func_is(), func_asize(), func_scope_begin(), func_del()
 @endif
 */
func_t *func_begin_eval(func_t *f)
{
  func_init();
  if      (f==NULL || !func_is(f,"begin"))                    { FUNC_ERROR_ARG1("func_begin_eval",f); }
  else if(func_asize(f)==0)                                   { func_scope_begin(NULL);        f=func_del(f); }
  else if(func_asize(f)==1 && func_is_strings(func_aget(f,0))){ func_scope_begin(FR(f->a[0])); f=func_del(f); }
  return f;
}

//////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: import basic.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_import_basic(n);
 @endcode
 @see func_init(), func_scope_set(), func_op_builtin_new(), func_op_def_new(), func_op_list_new()
 @else
 @brief 数式処理の登録・基本演算子。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_import_basic(n);
 @endcode
 @see func_init(), func_scope_set(), func_op_builtin_new(), func_op_def_new(), func_op_list_new()
 @endif
 */
void func_import_basic(int n)
{
  func_init();
  // default op for debug only
  func_scope_set(n,func_op_builtin_new());
  func_scope_set(n,func_op_def_new());
  func_scope_set(n,func_op_list_new());
  func_scope_set(n,func_op_table_new());
  func_scope_set(n,func_op_strings_new());
  func_scope_set(n,func_op_scope_new());
  // basic
  func_scope_set(n,func_op_nan_new());
  func_scope_set(n,func_op_inf_new());
  func_scope_set(n,func_op_zero_new());
  func_scope_set(n,func_op_one_new());
  func_scope_set(n,func_op_bigint_new());
  func_scope_set(n,func_op_real_new());
  func_scope_set(n,func_op_complex_new());
  func_scope_set(n,func_op_var_new());
  func_scope_set(n,func_op_add_new());
  func_scope_set(n,func_op_mul_new());
  func_scope_set(n,func_op_sqrt_new());
  func_scope_set(n,func_op_exp_new());
  func_scope_set(n,func_op_log_new());
  func_scope_set(n,func_op_pow_new());
  func_scope_set(n,func_op_sin_new());
  func_scope_set(n,func_op_cos_new());
  func_scope_set(n,func_op_tan_new());
  func_scope_set(n,func_op_asin_new());
  func_scope_set(n,func_op_acos_new());
  func_scope_set(n,func_op_atan_new());
  func_scope_set(n,func_op_sinh_new());
  func_scope_set(n,func_op_cosh_new());
  func_scope_set(n,func_op_tanh_new());
  func_scope_set(n,func_op_asinh_new());
  func_scope_set(n,func_op_acosh_new());
  func_scope_set(n,func_op_atanh_new());
  func_scope_set(n,func_op_ivec_new());
  func_scope_set(n,func_op_rvec_new());
  func_scope_set(n,func_op_cvec_new());
  func_scope_set(n,func_op_rmat_new());
  func_scope_set(n,func_op_cmat_new());
  func_scope_set(n,func_op_begin_new());
  func_scope_set(n,func_op_end_new());
  func_scope_set(n,func_op_set_new());
  func_scope_set(n,func_op_print_new());
  func_scope_set(n,func_op_eval_new());
  func_scope_set(n,func_op_evalf_new());
  func_scope_set(n,func_op_expand_new());
  func_scope_set(n,func_op_diff_new());
  func_scope_set(n,func_op_grad_new());
  func_scope_set(n,func_op_gbasis_new());
  func_scope_set(n,func_def("I", func_complex_i(),0,0));
  func_scope_set(n,func_def("i", func_sqrt(func_bigint_int(-1,1)),0,0));
  func_scope_set(n,func_def("PI",func_mul(func_atan(func_one()),func_bigint_int(4,1)),0,0));
  func_scope_set(n,func_def("Pi",func_mul(func_atan(func_one()),func_bigint_int(4,1)),0,0));
  func_scope_set(n,func_def("pi",func_mul(func_atan(func_one()),func_bigint_int(4,1)),0,0));
}


//EOF
