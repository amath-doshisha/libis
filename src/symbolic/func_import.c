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

#define FR(f) libis_func_retain(f)

///////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse an assignment or function definition into a set command. Return f unchanged on no match.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_set_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 代入または関数定義を解析して set 命令にする。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_set_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_set_script(func_t *f)
{
  strings *a=NULL,*b=NULL,*vlist=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"=",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"=",BLK0,BLK1,SPC);
      if(libis_strings_size(a)==2 && libis_str_match(libis_strings_at(a,0),"^%A%I*$",BLK0,BLK1)){
	g=libis_func_set(libis_func_def(libis_strings_at(a,0),libis_func_script(libis_strings_at(a,1)),0,FUNC_NOLIMIT));
      }else if(libis_strings_size(a)==2 && libis_str_match(libis_strings_at(a,0),"^%A%I*(%m*)$",BLK0,BLK1)){
	b=libis_strings_split_mask(libis_strings_at(a,0),BLK0,BLK1,SPC);
	if(libis_strings_size(b)==1){
	  g=libis_func_set(libis_func_def(libis_strings_at(b,0),libis_func_script(libis_strings_at(a,1)),0,0));
	}else if(libis_strings_size(b)>1){
	  vlist=libis_strings_split(libis_strings_at(b,1),",",BLK0,BLK1,SPC);
	  libis_func_scope_begin(libis_func_strings_strings(vlist));
	  g=libis_func_set(libis_func_def(libis_strings_at(b,0),libis_func_eval(libis_func_script(libis_strings_at(a,1))),libis_strings_size(vlist),libis_strings_size(vlist)));
	  libis_func_scope_end();
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  b=libis_strings_del(b);
  vlist=libis_strings_del(vlist);
  return g;
}

/**
 @if en
 @brief Build the operator descriptor for set.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_set_eval`.
 @code{.c}
 func_t * result = libis_func_op_set_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief set の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_set_eval`。
 @code{.c}
 func_t * result = libis_func_op_set_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_set_new(void)
{
  func_t *f=libis_func_builtin_new("set");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_COMMAND;
  libis_func_builtin_p(f)->eval=libis_func_set_eval;
  return f;
}

/**
 @if en
 @brief Construct a set command with argument f.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_set(f);
 @endcode
 @see libis_func_init()
 @else
 @brief f を引数とする set 命令を作る。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_set(f);
 @endcode
 @see libis_func_init()
 @endif
 */
func_t *libis_func_set(func_t *f)
{
  libis_func_init();
  return libis_func_arg1_new("set",f);
}

/**
 @if en
 @brief Register the sole argument of set in the current scope and release the command.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_set_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_set(), libis_func_aget()
 @else
 @brief set の唯一の引数を現在のスコープに登録して命令を解放する。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_set_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_set(), libis_func_aget()
 @endif
 */
func_t *libis_func_set_eval(func_t *f)
{
  libis_func_init();
  if(f==NULL || !libis_func_is(f,"set") || libis_func_asize(f)!=1){ FUNC_ERROR_ARG1("libis_func_set_eval",f); }
  libis_func_scope_set(0,FR(libis_func_aget(f,0)));
  f=libis_func_del(f);
  return f;
}

////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for end.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `type = FUNC_COMMAND`, `eval = libis_func_end_eval`.
 @code{.c}
 func_t * result = libis_func_op_end_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief end の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `type = FUNC_COMMAND`, `eval = libis_func_end_eval`。
 @code{.c}
 func_t * result = libis_func_op_end_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_end_new(void)
{
  func_t *f=libis_func_builtin_new("end");
  libis_func_builtin_p(f)->type=FUNC_COMMAND;
  libis_func_builtin_p(f)->eval=libis_func_end_eval;
  return f;
}

/**
 @if en
 @brief Construct a zero-argument end command.
 @return An owned expression to evaluate or release.
 @code{.c}
 func_t * result = libis_func_end();
 @endcode
 @else
 @brief 引数を持たない end 命令を作る。
 @return 評価または解放する式。
 @code{.c}
 func_t * result = libis_func_end();
 @endcode
 @endif
 */
func_t *libis_func_end(void)
{
  libis_func_init();
  return libis_func_new("end");
}

/**
 @if en
 @brief Close the current non-root scope and release the end command.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_end_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_end(), libis_func_del()
 @else
 @brief 最外以外の現在のスコープを閉じて end 命令を解放する。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_end_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_end(), libis_func_del()
 @endif
 */
func_t *libis_func_end_eval(func_t *f)
{
  libis_func_init();
  if(f==NULL || !libis_func_is(f,"end") || libis_func_asize(f)!=0){ FUNC_ERROR_ARG1("libis_func_end_eval",f); }
  libis_func_scope_end();
  f=libis_func_del(f);
  return NULL;
}

///////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for begin.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 0`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_begin_eval`.
 @code{.c}
 func_t * result = libis_func_op_begin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief begin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 0`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_begin_eval`。
 @code{.c}
 func_t * result = libis_func_op_begin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_begin_new(void)
{
  func_t *f=libis_func_builtin_new("begin");
  libis_func_builtin_p(f)->amin=0;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_COMMAND;
  libis_func_builtin_p(f)->eval=libis_func_begin_eval;
  return f;
}

/**
 @if en
 @brief Construct a begin command with argument f.
 @param[in] f Transfer a string-list node containing variable names. Use an empty list to introduce no variables.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_begin(f);
 @endcode
 @see libis_func_init()
 @else
 @brief f を引数とする begin 命令を作る。
 @param[in] f 変数名を格納した文字列リストノードを渡し、所有権を移す。変数を指定しない場合は空のリストを渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_begin(f);
 @endcode
 @see libis_func_init()
 @endif
 */
func_t *libis_func_begin(func_t *f)
{
  libis_func_init();
  return libis_func_arg1_new("begin",f);
}

/**
 @if en
 @brief Open a scope for a begin command with no arguments or one string list.
 @param[in] f Transfer one owned reference.
 @return NULL on success. For a begin command with unsupported arguments, return the command unchanged.
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_begin_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_begin(), libis_func_del()
 @else
 @brief 引数なしまたは文字列リスト一つを持つ begin 命令でスコープを開始する。
 @param[in] f 所有する参照を一つ渡す。
 @return 成功時は NULL。begin 命令の引数が未対応なら命令をそのまま返す。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_begin_eval(f);
 @endcode
 @see libis_func_init(), libis_func_is(), libis_func_asize(), libis_func_scope_begin(), libis_func_del()
 @endif
 */
func_t *libis_func_begin_eval(func_t *f)
{
  libis_func_init();
  if      (f==NULL || !libis_func_is(f,"begin"))                    { FUNC_ERROR_ARG1("libis_func_begin_eval",f); }
  else if(libis_func_asize(f)==0)                                   { libis_func_scope_begin(NULL);        f=libis_func_del(f); }
  else if(libis_func_asize(f)==1 && libis_func_is_strings(libis_func_aget(f,0))){ libis_func_scope_begin(FR(f->a[0])); f=libis_func_del(f); }
  return f;
}

//////////////////////////////////////////////////////

/**
 @if en
 @brief Register the basic operators in scope n.
 @param[in] n Scope distance. Zero means current, and the absolute value selects an enclosing level.
 @details Also define I, i, PI, Pi and pi. No return value.
 @code{.c}
 libis_func_import_basic(n);
 @endcode
 @see libis_func_init(), libis_func_scope_set(), libis_func_op_builtin_new(), libis_func_op_def_new(), libis_func_op_list_new()
 @else
 @brief スコープ n に基本演算子を登録する。
 @param[in] n スコープの距離。0 は現在位置、絶対値が外側へたどる階層数。
 @details I、i、PI、Pi、pi も定義する。戻り値なし。
 @code{.c}
 libis_func_import_basic(n);
 @endcode
 @see libis_func_init(), libis_func_scope_set(), libis_func_op_builtin_new(), libis_func_op_def_new(), libis_func_op_list_new()
 @endif
 */
void libis_func_import_basic(int n)
{
  libis_func_init();
  // default op for debug only
  libis_func_scope_set(n,libis_func_op_builtin_new());
  libis_func_scope_set(n,libis_func_op_def_new());
  libis_func_scope_set(n,libis_func_op_list_new());
  libis_func_scope_set(n,libis_func_op_table_new());
  libis_func_scope_set(n,libis_func_op_strings_new());
  libis_func_scope_set(n,libis_func_op_scope_new());
  // basic
  libis_func_scope_set(n,libis_func_op_nan_new());
  libis_func_scope_set(n,libis_func_op_inf_new());
  libis_func_scope_set(n,libis_func_op_zero_new());
  libis_func_scope_set(n,libis_func_op_one_new());
  libis_func_scope_set(n,libis_func_op_bigint_new());
  libis_func_scope_set(n,libis_func_op_real_new());
  libis_func_scope_set(n,libis_func_op_complex_new());
  libis_func_scope_set(n,libis_func_op_var_new());
  libis_func_scope_set(n,libis_func_op_add_new());
  libis_func_scope_set(n,libis_func_op_mul_new());
  libis_func_scope_set(n,libis_func_op_sqrt_new());
  libis_func_scope_set(n,libis_func_op_exp_new());
  libis_func_scope_set(n,libis_func_op_log_new());
  libis_func_scope_set(n,libis_func_op_pow_new());
  libis_func_scope_set(n,libis_func_op_sin_new());
  libis_func_scope_set(n,libis_func_op_cos_new());
  libis_func_scope_set(n,libis_func_op_tan_new());
  libis_func_scope_set(n,libis_func_op_asin_new());
  libis_func_scope_set(n,libis_func_op_acos_new());
  libis_func_scope_set(n,libis_func_op_atan_new());
  libis_func_scope_set(n,libis_func_op_sinh_new());
  libis_func_scope_set(n,libis_func_op_cosh_new());
  libis_func_scope_set(n,libis_func_op_tanh_new());
  libis_func_scope_set(n,libis_func_op_asinh_new());
  libis_func_scope_set(n,libis_func_op_acosh_new());
  libis_func_scope_set(n,libis_func_op_atanh_new());
  libis_func_scope_set(n,libis_func_op_ivec_new());
  libis_func_scope_set(n,libis_func_op_rvec_new());
  libis_func_scope_set(n,libis_func_op_cvec_new());
  libis_func_scope_set(n,libis_func_op_rmat_new());
  libis_func_scope_set(n,libis_func_op_cmat_new());
  libis_func_scope_set(n,libis_func_op_begin_new());
  libis_func_scope_set(n,libis_func_op_end_new());
  libis_func_scope_set(n,libis_func_op_set_new());
  libis_func_scope_set(n,libis_func_op_print_new());
  libis_func_scope_set(n,libis_func_op_eval_new());
  libis_func_scope_set(n,libis_func_op_evalf_new());
  libis_func_scope_set(n,libis_func_op_expand_new());
  libis_func_scope_set(n,libis_func_op_diff_new());
  libis_func_scope_set(n,libis_func_op_grad_new());
  libis_func_scope_set(n,libis_func_op_gbasis_new());
  libis_func_scope_set(n,libis_func_def("I", libis_func_complex_i(),0,0));
  libis_func_scope_set(n,libis_func_def("i", libis_func_sqrt(libis_func_bigint_int(-1,1)),0,0));
  libis_func_scope_set(n,libis_func_def("PI",libis_func_mul(libis_func_atan(libis_func_one()),libis_func_bigint_int(4,1)),0,0));
  libis_func_scope_set(n,libis_func_def("Pi",libis_func_mul(libis_func_atan(libis_func_one()),libis_func_bigint_int(4,1)),0,0));
  libis_func_scope_set(n,libis_func_def("pi",libis_func_mul(libis_func_atan(libis_func_one()),libis_func_bigint_int(4,1)),0,0));
}


//EOF
