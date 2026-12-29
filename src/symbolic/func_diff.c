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

#define FR(F) libis_func_retain(F)

/////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Differentiate terms of type var.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_var(f, var);
 @endcode
 @see libis_func_is_var(), libis_ivec_first_index_if(), libis_func_var_size(), libis_func_zero(), libis_func_clone()
 @else
 @brief 変数の微分。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_var(f, var);
 @endcode
 @see libis_func_is_var(), libis_ivec_first_index_if(), libis_func_var_size(), libis_func_zero(), libis_func_clone()
 @endif
 */
func_t *libis_func_diff_var(func_t *f, int var)
{
  int n,m;
  func_t *fx=NULL;
  if(!libis_func_is_var(f)){ FUNC_ERROR_ARG1("libis_func_diff_var",f); }
  n=libis_ivec_first_index_if(libis_func_var_size(f),f->p.var->num,var);
  if(n<0) { fx=libis_func_zero(); }
  else{
    fx=libis_func_clone(FR(f));
    m=fx->p.var->pow[n];
    if(m==INT_MIN) LIBIS_FAIL();
    fx->p.var->pow[n]--;
    fx=libis_func_var_check_mul(fx);
    fx=libis_func_mul(libis_func_bigint_int(m,1),fx);
  }
  f=libis_func_del(f);
  return fx;
}

/////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Differentiate terms of type pow.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_pow(f, var);
 @endcode
 @see libis_func_is(), libis_func_diff(), libis_func_var1(), libis_func_mul(), libis_func_log()
 @else
 @brief べきの微分。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_pow(f, var);
 @endcode
 @see libis_func_is(), libis_func_diff(), libis_func_var1(), libis_func_mul(), libis_func_log()
 @endif
 */
func_t *libis_func_diff_pow(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*h=NULL,*gx=NULL,*hx=NULL;
  if(!libis_func_is(f,"pow")){ FUNC_ERROR_ARG1("libis_func_diff_pow",f); }
  g=f->a[0];
  h=f->a[1];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  hx=libis_func_diff(FR(h),libis_func_var1(var,1));
  hx=libis_func_mul(hx,libis_func_log(FR(g)));
  gx=libis_func_mul(gx,FR(h));
  gx=libis_func_div(gx,FR(g));
  gx=libis_func_add(gx,hx);
  fx=libis_func_mul(FR(f),gx);
  f=libis_func_del(f);
  return fx;
}

/////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Differentiate terms of type pow n.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_pow_n(f, var);
 @endcode
 @see libis_func_has_power(), libis_func_power(), libis_func_clone(), libis_func_set_power(), libis_func_diff()
 @else
 @brief べき・整数指数の微分。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_pow_n(f, var);
 @endcode
 @see libis_func_has_power(), libis_func_power(), libis_func_clone(), libis_func_set_power(), libis_func_diff()
 @endif
 */
func_t *libis_func_diff_pow_n(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL;
  if(!libis_func_has_power(f) || libis_func_power(f)==1){ FUNC_ERROR_ARG1("libis_func_diff_pow_n",f); }
  g=libis_func_clone(FR(f));
  libis_func_set_power(g,1);
  g=libis_func_diff(g,libis_func_var1(var,1));
  fx=libis_func_clone(FR(f));
  if(libis_func_power(fx)==INT_MIN) LIBIS_FAIL();
  libis_func_set_power(fx,libis_func_power(fx)-1);
  fx=libis_func_mul(libis_func_bigint_int(libis_func_power(f),1),fx);
  fx=libis_func_mul(fx,g);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a add node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_add_pow1(f, var);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_add()
 @else
 @brief 指数が 1 の add ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_add_pow1(f, var);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_add()
 @endif
 */
func_t *libis_func_diff_add_pow1(func_t *f, int var)
{
  int i;
  func_t *fx=NULL;
  if(!libis_func_is_add(f) || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_add_pow1",f); }
  fx=libis_func_zero();
  for(i=0; i<libis_func_asize(f); i++){
    fx=libis_func_add(fx,libis_func_diff(FR(f->a[i]),libis_func_var1(var,1)));
  }
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a mul node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_mul_pow1(f, var);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_clone()
 @else
 @brief 指数が 1 の mul ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_mul_pow1(f, var);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_clone()
 @endif
 */
func_t *libis_func_diff_mul_pow1(func_t *f, int var)
{
  int i;
  func_t *fx=NULL,*g=NULL;
  if(!libis_func_is_mul(f) || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_mul_pow1",f); }
  fx=libis_func_zero();
  for(i=0; i<libis_func_asize(f); i++){
    g=libis_func_clone(FR(f));
    g->a[i]=libis_func_del(g->a[i]);
    g=libis_func_mul_eval(g);
    fx=libis_func_add(fx,libis_func_mul(g,libis_func_diff(FR(f->a[i]),libis_func_var1(var,1))));
  }
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a sqrt node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_sqrt_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の sqrt ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_sqrt_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_sqrt_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"sqrt") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_sqrt_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_div(gx,libis_func_sqrt(FR(g))),libis_func_bigint_int(1,2));
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a exp node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_exp_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の exp ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_exp_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_exp_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"exp") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_exp_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_exp(FR(g)),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a log node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_log_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_div()
 @else
 @brief 指数が 1 の log ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_log_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_div()
 @endif
 */
func_t *libis_func_diff_log_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"log") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_log_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_div(gx,FR(g));
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a sin node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_sin_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の sin ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_sin_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_sin_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"sin") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_sin_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_cos(FR(g)),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a cos node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_cos_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の cos ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_cos_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_cos_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"cos") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_cos_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_mul(libis_func_sin(FR(g)),libis_func_bigint_int(-1,1)),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a tan node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_tan_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の tan ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_tan_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_tan_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"tan") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_tan_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_pow_n(libis_func_cos(FR(g)),-2),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a sinh node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_sinh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の sinh ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_sinh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_sinh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"sinh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_sinh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_cosh(FR(g)),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a cosh node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_cosh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の cosh ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_cosh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_cosh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"cosh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_cosh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_sinh(FR(g)),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a tanh node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_tanh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @else
 @brief 指数が 1 の tanh ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_tanh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_tanh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL;
  if(!libis_func_is(f,"tanh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_tanh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  fx=libis_func_mul(libis_func_pow_n(libis_func_cosh(FR(g)),-2),gx);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a asin node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_asin_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @else
 @brief 指数が 1 の asin ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_asin_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_diff_asin_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"asin") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_asin_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  h=libis_func_pow_n(FR(g),2);
  h=libis_func_sub(libis_func_one(),h);
  h=libis_func_sqrt(h);
  fx=libis_func_div(gx,h);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a acos node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_acos_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @else
 @brief 指数が 1 の acos ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_acos_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_diff_acos_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"acos") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_acos_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  h=libis_func_pow_n(FR(g),2);
  h=libis_func_sub(libis_func_one(),h);
  h=libis_func_sqrt(h);
  fx=libis_func_div(gx,h);
  fx=libis_func_mul(fx,libis_func_bigint_int(-1,1));
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a atan node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_atan_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @else
 @brief 指数が 1 の atan ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_atan_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_diff_atan_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"atan") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_atan_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  h=libis_func_pow_n(FR(g),2);
  h=libis_func_add(h,libis_func_one());
  fx=libis_func_div(gx,h);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a asinh node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_asinh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @else
 @brief 指数が 1 の asinh ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_asinh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_diff_asinh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"asinh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_asinh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  h=libis_func_pow_n(FR(g),2);
  h=libis_func_add(h,libis_func_one());
  h=libis_func_sqrt(h);
  fx=libis_func_div(gx,h);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate acosh(g) using the product of the principal square roots of g−1 and g+1.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_acosh_pow1(f, var);
 @endcode
 @see libis_func_diff(), libis_func_sqrt(), libis_func_mul()
 @else
 @brief g−1 と g+1 の平方根の主値の積を用いて acosh(g) を微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_acosh_pow1(f, var);
 @endcode
 @see libis_func_diff(), libis_func_sqrt(), libis_func_mul()
 @endif
 */
func_t *libis_func_diff_acosh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"acosh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_acosh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  /* Keep the two principal square roots separate across the complex plane. */
  h=libis_func_sqrt(libis_func_sub(FR(g),libis_func_one()));
  h=libis_func_mul(h,libis_func_sqrt(libis_func_add(FR(g),libis_func_one())));
  fx=libis_func_div(gx,h);
  f=libis_func_del(f);
  return fx;
}

/**
 @if en
 @brief Differentiate a atanh node with stored exponent one.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_atanh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @else
 @brief 指数が 1 の atanh ノードを微分する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_atanh_pow1(f, var);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_diff(), libis_func_var1(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_diff_atanh_pow1(func_t *f, int var)
{
  func_t *fx=NULL,*g=NULL,*gx=NULL,*h=NULL;
  if(!libis_func_is(f,"atanh") || libis_func_power(f)!=1){ FUNC_ERROR_ARG1("libis_func_diff_atanh_pow1",f); }
  g=f->a[0];
  gx=libis_func_diff(FR(g),libis_func_var1(var,1));
  h=libis_func_pow_n(FR(g),2);
  h=libis_func_sub(libis_func_one(),h);
  fx=libis_func_div(gx,h);
  f=libis_func_del(f);
  return fx;
}

////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Differentiate terms of type list.
 @param[in] f Transfer one owned reference.
 @param[in] var Index of the differentiation variable.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_list(f, var);
 @endcode
 @see libis_func_is_list(), libis_func_list(), libis_func_asize(), libis_func_diff(), libis_func_var1()
 @else
 @brief リストの微分。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] var 微分する変数の番号。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_list(f, var);
 @endcode
 @see libis_func_is_list(), libis_func_list(), libis_func_asize(), libis_func_diff(), libis_func_var1()
 @endif
 */
func_t *libis_func_diff_list(func_t *f, int var)
{
  int i;
  func_t *fx=NULL;
  if(!libis_func_is_list(f)){ FUNC_ERROR_ARG1("libis_func_diff_list",f); }
  fx=libis_func_list(libis_func_asize(f));
  for(i=0; i<libis_func_asize(f); i++){
    fx->a[i]=libis_func_diff(FR(f->a[i]),libis_func_var1(var,1));
  }
  f=libis_func_del(f);
  return fx;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for diff.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 2`, `amax = 2`, `eval = libis_func_diff_eval`.
 @code{.c}
 func_t * result = libis_func_op_diff_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief diff の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 2`, `amax = 2`, `eval = libis_func_diff_eval`。
 @code{.c}
 func_t * result = libis_func_op_diff_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_diff_new(void)
{
  func_t *f=libis_func_builtin_new("diff");
  libis_func_builtin_p(f)->amin=2;
  libis_func_builtin_p(f)->amax=2;
  libis_func_builtin_p(f)->eval=libis_func_diff_eval;
  return f;
}

/**
 @if en
 @brief Differentiate f with respect to x.
 @param[in] f Transfer one owned reference.
 @param[in] x Transfer a single variable with exponent one.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_diff(f, x);
 @endcode
 @see libis_func_arg2_new()
 @else
 @brief f を x で微分。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] x 指数 1 の変数一つの所有権を渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_diff(f, x);
 @endcode
 @see libis_func_arg2_new()
 @endif
 */
func_t *libis_func_diff(func_t *f, func_t *x)
{
  return libis_func_diff_eval(libis_func_arg2_new("diff",f,x));
}

/**
 @if en
 @brief Evaluate or simplify diff.
 @param[in] g Transfer one owned reference.
 @return Owned derivative. If the operation is unsupported, the diff node is returned unevaluated.
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_diff_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_1var(), libis_func_var_num()
 @else
 @brief 微分を評価・簡約。
 @param[in] g 所有する参照を一つ渡す。
 @return 導関数の所有参照。演算が未対応の場合は未評価の diff ノードを返す。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_diff_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_1var(), libis_func_var_num()
 @endif
 */
func_t *libis_func_diff_eval(func_t *g)
{
  int var;
  func_t *fx=NULL,*f=NULL,*x=NULL;
  if(g==NULL || !libis_func_is(g,"diff") || libis_func_asize(g)!=2){ FUNC_ERROR_ARG1("libis_func_diff_eval",g); }
  f=libis_func_aget(g,0);
  x=libis_func_aget(g,1);
  if(f==NULL || x==NULL || !libis_func_is_1var(x)){ FUNC_ERROR_ARG2("libis_func_diff_eval",f,x); }
  var=libis_func_var_num(x,0);
  if     (libis_func_is_zero(f))                       { fx=libis_func_zero(); }
  else if(libis_func_is_one(f))                        { fx=libis_func_zero(); }
  else if(libis_func_is_bigint(f))                     { fx=libis_func_zero(); }
  else if(libis_func_is_real(f))                       { fx=libis_func_zero(); }
  else if(libis_func_is_complex(f))                    { fx=libis_func_zero(); }
  else if(libis_func_is_var(f))                        { fx=libis_func_diff_var(FR(f),var); }
  else if(libis_func_is(f,"pow"))                      { fx=libis_func_diff_pow(FR(f),var); }
  else if(libis_func_is_list(f))                       { fx=libis_func_diff_list(FR(f),var); }
  else if(libis_func_is(f,"ivec")){ fx=libis_func_list_zeros(libis_func_ivec_size(f)); }
  else if(libis_func_is(f,"rvec"))                     { fx=libis_func_list_zeros(libis_func_rvec_size(f)); }
  else if(libis_func_is(f,"cvec"))                     { fx=libis_func_list_zeros(libis_func_cvec_size(f)); }
  else if(libis_func_is(f,"rmat"))                     { fx=libis_func_list_zeros2(libis_func_rmat_rows(f),libis_func_rmat_cols(f)); }
  else if(libis_func_is(f,"cmat"))                     { fx=libis_func_list_zeros2(libis_func_cmat_rows(f),libis_func_cmat_cols(f)); }
  else if(libis_func_is_add(f)     && libis_func_power(f)==1){ fx=libis_func_diff_add_pow1(FR(f),var); }   // (add)^1
  else if(libis_func_is_mul(f)     && libis_func_power(f)==1){ fx=libis_func_diff_mul_pow1(FR(f),var); }   // (mul)^1
  else if(libis_func_is(f,"sqrt")  && libis_func_power(f)==1){ fx=libis_func_diff_sqrt_pow1(FR(f),var); }  // sqrt^1
  else if(libis_func_is(f,"exp")   && libis_func_power(f)==1){ fx=libis_func_diff_exp_pow1(FR(f),var); }   // exp^1
  else if(libis_func_is(f,"log")   && libis_func_power(f)==1){ fx=libis_func_diff_log_pow1(FR(f),var); }   // log^1
  else if(libis_func_is(f,"sin")   && libis_func_power(f)==1){ fx=libis_func_diff_sin_pow1(FR(f),var); }   // sin^1
  else if(libis_func_is(f,"cos")   && libis_func_power(f)==1){ fx=libis_func_diff_cos_pow1(FR(f),var); }   // cos^1
  else if(libis_func_is(f,"tan")   && libis_func_power(f)==1){ fx=libis_func_diff_tan_pow1(FR(f),var); }   // tan^1
  else if(libis_func_is(f,"sinh")  && libis_func_power(f)==1){ fx=libis_func_diff_sinh_pow1(FR(f),var); }  // sinh^1
  else if(libis_func_is(f,"cosh")  && libis_func_power(f)==1){ fx=libis_func_diff_cosh_pow1(FR(f),var); }  // cosh^1
  else if(libis_func_is(f,"tanh")  && libis_func_power(f)==1){ fx=libis_func_diff_tanh_pow1(FR(f),var); }  // tanh^1
  else if(libis_func_is(f,"asin")  && libis_func_power(f)==1){ fx=libis_func_diff_asin_pow1(FR(f),var); }  // asin^1
  else if(libis_func_is(f,"acos")  && libis_func_power(f)==1){ fx=libis_func_diff_acos_pow1(FR(f),var); }  // acos^1
  else if(libis_func_is(f,"atan")  && libis_func_power(f)==1){ fx=libis_func_diff_atan_pow1(FR(f),var); }  // atan^1
  else if(libis_func_is(f,"asinh") && libis_func_power(f)==1){ fx=libis_func_diff_asinh_pow1(FR(f),var); } // asinh^1
  else if(libis_func_is(f,"acosh") && libis_func_power(f)==1){ fx=libis_func_diff_acosh_pow1(FR(f),var); } // acosh^1
  else if(libis_func_is(f,"atanh") && libis_func_power(f)==1){ fx=libis_func_diff_atanh_pow1(FR(f),var); } // atanh^1
  else if(libis_func_has_power(f) && libis_func_power(f)!=1) { fx=libis_func_diff_pow_n(FR(f),var); }      // (???)^p with p!=1
  else                                           { fx=FR(g); }                           // otherwise
  g=libis_func_del(g);
  return fx;
}

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for grad.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 2`, `eval = libis_func_grad_eval`.
 @code{.c}
 func_t * result = libis_func_op_grad_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief grad の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 2`, `eval = libis_func_grad_eval`。
 @code{.c}
 func_t * result = libis_func_op_grad_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_grad_new(void)
{
  func_t *f=libis_func_builtin_new("grad");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=2;
  libis_func_builtin_p(f)->eval=libis_func_grad_eval;
  return f;
}

/**
 @if en
 @brief Compute a gradient for a scalar or a row of partial derivatives for each list element.
 @param[in] f Transfer one owned reference.
 @param[in] x Transfer a variable list or a nonnegative count. Only for a list f, NULL defaults to the length of f.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_grad(f, x);
 @endcode
 @see libis_func_arg1_new(), libis_func_arg2_new()
 @else
 @brief スカラーの勾配、またはリストの各要素について偏導関数の行を求める。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] x 変数リストまたは非負の変数数の所有権を渡す。f がリストのときだけ NULL を指定でき、その長さを変数数とする。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_grad(f, x);
 @endcode
 @see libis_func_arg1_new(), libis_func_arg2_new()
 @endif
 */
func_t *libis_func_grad(func_t *f, func_t *x)
{
  if(x==NULL){ return libis_func_grad_eval(libis_func_arg1_new("grad",f)); }
  else       { return libis_func_grad_eval(libis_func_arg2_new("grad",f,x)); }
}

/**
 @if en
 @brief Evaluate grad with a variable list or a count of consecutive variables starting at index zero.
 @param[in] h Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_grad_eval(h);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_list(), libis_func_bigint_int()
 @else
 @brief 変数リスト、または番号 0 から始まる連続する変数の個数を用いて grad を評価する。
 @param[in] h 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_grad_eval(h);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_list(), libis_func_bigint_int()
 @endif
 */
func_t *libis_func_grad_eval(func_t *h)
{
  int j,n=0;
  func_t *g=NULL,*f=NULL,*x=NULL;
  if(h==NULL || !libis_func_is(h,"grad") || libis_func_asize(h)<1 || libis_func_asize(h)>2){ FUNC_ERROR_ARG1("libis_func_grad_eval",h); }
  f=libis_func_aget(h,0);
  if(libis_func_asize(h)<2 && libis_func_is_list(f)){ x=libis_func_bigint_int(libis_func_asize(f),1); }
  else if(libis_func_asize(h)>1)              { x=FR(libis_func_aget(h,1)); }
  if     (libis_func_is_list(x))              { n=libis_func_asize(x); }
  else if(libis_func_is_zero(x)) n=0;
  else if(libis_func_is_one(x)) n=1;
  else if(libis_func_bigint_is_integer(x))    { n=libis_func_bigint_get_si(x); }
  else                                  { FUNC_ERROR_ARG2("libis_func_grad_eval",f,x); }
  if(libis_func_is_list(f)){
    g=libis_func_list(libis_func_asize(f));
    for(j=0; j<libis_func_asize(f); j++){
      libis_func_aset(g,j,libis_func_grad(FR(f->a[j]),FR(x)));
    }    
  }else{
    g=libis_func_list(n);
    for(j=0; j<n; j++){
      if(libis_func_is_list(x)){ libis_func_aset(g,j,libis_func_diff(FR(f),FR(libis_func_aget(x,j)))); }
      else               { libis_func_aset(g,j,libis_func_diff(FR(f),libis_func_var1(j,1))); }
    }
  }
  x=libis_func_del(x);
  h=libis_func_del(h);
  return g;
}

//EOF
