/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for print.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_print_eval`.
 @code{.c}
 func_t * result = libis_func_op_print_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief print の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = libis_func_print_eval`。
 @code{.c}
 func_t * result = libis_func_op_print_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_print_new(void)
{
  func_t *f=libis_func_builtin_new("print");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_COMMAND;
  libis_func_builtin_p(f)->eval=libis_func_print_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for evalf.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = libis_func_evalf_eval`.
 @code{.c}
 func_t * result = libis_func_op_evalf_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief evalf の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = libis_func_evalf_eval`。
 @code{.c}
 func_t * result = libis_func_op_evalf_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_evalf_new(void)
{
  func_t *f=libis_func_builtin_new("evalf");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->eval=libis_func_evalf_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for expand.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = libis_func_expand_eval`.
 @code{.c}
 func_t * result = libis_func_op_expand_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief expand の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = libis_func_expand_eval`。
 @code{.c}
 func_t * result = libis_func_op_expand_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_expand_new(void)
{
  func_t *f=libis_func_builtin_new("expand");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->eval=libis_func_expand_eval;
  return f;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for gbasis.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `eval = libis_func_gbasis_eval`.
 @code{.c}
 func_t * result = libis_func_op_gbasis_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief gbasis の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `eval = libis_func_gbasis_eval`。
 @code{.c}
 func_t * result = libis_func_op_gbasis_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_gbasis_new(void)
{
  func_t *f=libis_func_builtin_new("gbasis");
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->eval=libis_func_gbasis_eval;
  return f;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for sqrt.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_SQRT`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sqrt_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_sqrt_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief sqrt の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SQRT`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sqrt_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_sqrt_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_sqrt_new(void)
{
  func_t *f=libis_func_builtin_new("sqrt");
  libis_func_builtin_p(f)->order=FUNC_ORDER_SQRT;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_sqrt_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for exp.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_EXP`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_exp_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_exp_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief exp の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_EXP`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_exp_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_exp_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_exp_new(void)
{
  func_t *f=libis_func_builtin_new("exp");
  libis_func_builtin_p(f)->order=FUNC_ORDER_EXP;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_exp_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for log.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_LOG`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_log_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_log_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief log の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_LOG`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_log_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_log_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_log_new(void)
{
  func_t *f=libis_func_builtin_new("log");
  libis_func_builtin_p(f)->order=FUNC_ORDER_LOG;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_log_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for sin.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_SIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sin_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_sin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief sin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sin_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_sin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_sin_new(void)
{
  func_t *f=libis_func_builtin_new("sin");
  libis_func_builtin_p(f)->order=FUNC_ORDER_SIN;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_sin_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cos.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_COS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_cos_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_cos_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief cos の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_cos_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_cos_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_cos_new(void)
{
  func_t *f=libis_func_builtin_new("cos");
  libis_func_builtin_p(f)->order=FUNC_ORDER_COS;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_cos_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for tan.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_TAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_tan_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_tan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief tan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_tan_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_tan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_tan_new(void)
{
  func_t *f=libis_func_builtin_new("tan");
  libis_func_builtin_p(f)->order=FUNC_ORDER_TAN;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_tan_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for asin.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ASIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_asin_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_asin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief asin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ASIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_asin_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_asin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_asin_new(void)
{
  func_t *f=libis_func_builtin_new("asin");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ASIN;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_asin_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for acos.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ACOS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_acos_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_acos_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief acos の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ACOS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_acos_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_acos_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_acos_new(void)
{
  func_t *f=libis_func_builtin_new("acos");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ACOS;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_acos_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for atan.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ATAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_atan_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_atan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief atan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ATAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_atan_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_atan_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_atan_new(void)
{
  func_t *f=libis_func_builtin_new("atan");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ATAN;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_atan_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for sinh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_SINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sinh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_sinh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief sinh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_sinh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_sinh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_sinh_new(void)
{
  func_t *f=libis_func_builtin_new("sinh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_SINH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_sinh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cosh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_COSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_cosh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_cosh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief cosh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_cosh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_cosh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_cosh_new(void)
{
  func_t *f=libis_func_builtin_new("cosh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_COSH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_cosh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for tanh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_TANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_tanh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_tanh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief tanh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_tanh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_tanh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_tanh_new(void)
{
  func_t *f=libis_func_builtin_new("tanh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_TANH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_tanh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for asinh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ASINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_asinh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_asinh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief asinh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ASINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_asinh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_asinh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_asinh_new(void)
{
  func_t *f=libis_func_builtin_new("asinh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ASINH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_asinh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for acosh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ACOSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_acosh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_acosh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief acosh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ACOSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_acosh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_acosh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_acosh_new(void)
{
  func_t *f=libis_func_builtin_new("acosh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ACOSH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_acosh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for atanh.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ATANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_atanh_eval`, `print = libis_func_print_args`.
 @code{.c}
 func_t * result = libis_func_op_atanh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief atanh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ATANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `p_new = libis_func_pow_p_new`, `p_del = libis_func_pow_p_del`, `p_clone = libis_func_pow_p_clone`, `p_cmp = libis_func_power_cmp`, `eval = libis_func_atanh_eval`, `print = libis_func_print_args`。
 @code{.c}
 func_t * result = libis_func_op_atanh_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_atanh_new(void)
{
  func_t *f=libis_func_builtin_new("atanh");
  libis_func_builtin_p(f)->order=FUNC_ORDER_ATANH;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_atanh_eval;
  libis_func_builtin_p(f)->print=libis_func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for ivec.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_IVEC`, `ptype = FUNC_P_IVEC`, `p_new = libis_func_ivec_p_new`, `p_del = libis_func_ivec_p_del`, `p_clone = libis_func_ivec_p_clone`, `p_cmp = libis_func_ivec_cmp`, `print = libis_func_print_ivec`.
 @code{.c}
 func_t * result = libis_func_op_ivec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief ivec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_IVEC`, `ptype = FUNC_P_IVEC`, `p_new = libis_func_ivec_p_new`, `p_del = libis_func_ivec_p_del`, `p_clone = libis_func_ivec_p_clone`, `p_cmp = libis_func_ivec_cmp`, `print = libis_func_print_ivec`。
 @code{.c}
 func_t * result = libis_func_op_ivec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_ivec_new(void)
{
  func_t *f=libis_func_builtin_new("ivec");
  libis_func_builtin_p(f)->order=FUNC_ORDER_IVEC;
  libis_func_builtin_p(f)->ptype=FUNC_P_IVEC;
  libis_func_builtin_p(f)->p_new=libis_func_ivec_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_ivec_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_ivec_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_ivec_cmp;
  libis_func_builtin_p(f)->print=libis_func_print_ivec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for rvec.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_RVEC`, `ptype = FUNC_P_RVEC`, `p_new = libis_func_rvec_p_new`, `p_del = libis_func_rvec_p_del`, `p_clone = libis_func_rvec_p_clone`, `p_cmp = libis_func_rvec_cmp`, `print = libis_func_print_rvec`.
 @code{.c}
 func_t * result = libis_func_op_rvec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief rvec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_RVEC`, `ptype = FUNC_P_RVEC`, `p_new = libis_func_rvec_p_new`, `p_del = libis_func_rvec_p_del`, `p_clone = libis_func_rvec_p_clone`, `p_cmp = libis_func_rvec_cmp`, `print = libis_func_print_rvec`。
 @code{.c}
 func_t * result = libis_func_op_rvec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_rvec_new(void)
{
  func_t *f=libis_func_builtin_new("rvec");
  libis_func_builtin_p(f)->order=FUNC_ORDER_RVEC;
  libis_func_builtin_p(f)->ptype=FUNC_P_RVEC;
  libis_func_builtin_p(f)->p_new=libis_func_rvec_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_rvec_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_rvec_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_rvec_cmp;
  libis_func_builtin_p(f)->print=libis_func_print_rvec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cvec.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_CVEC`, `ptype = FUNC_P_CVEC`, `p_new = libis_func_cvec_p_new`, `p_del = libis_func_cvec_p_del`, `p_clone = libis_func_cvec_p_clone`, `p_cmp = libis_func_cvec_cmp`, `print = libis_func_print_cvec`.
 @code{.c}
 func_t * result = libis_func_op_cvec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief cvec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_CVEC`, `ptype = FUNC_P_CVEC`, `p_new = libis_func_cvec_p_new`, `p_del = libis_func_cvec_p_del`, `p_clone = libis_func_cvec_p_clone`, `p_cmp = libis_func_cvec_cmp`, `print = libis_func_print_cvec`。
 @code{.c}
 func_t * result = libis_func_op_cvec_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_cvec_new(void)
{
  func_t *f=libis_func_builtin_new("cvec");
  libis_func_builtin_p(f)->order=FUNC_ORDER_CVEC;
  libis_func_builtin_p(f)->ptype=FUNC_P_CVEC;
  libis_func_builtin_p(f)->p_new=libis_func_cvec_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_cvec_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_cvec_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_cvec_cmp;
  libis_func_builtin_p(f)->print=libis_func_print_cvec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for rmat.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_RMAT`, `ptype = FUNC_P_RMAT`, `p_new = libis_func_rmat_p_new`, `p_del = libis_func_rmat_p_del`, `p_clone = libis_func_rmat_p_clone`, `p_cmp = libis_func_rmat_cmp`, `print = libis_func_print_rmat`.
 @code{.c}
 func_t * result = libis_func_op_rmat_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief rmat の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_RMAT`, `ptype = FUNC_P_RMAT`, `p_new = libis_func_rmat_p_new`, `p_del = libis_func_rmat_p_del`, `p_clone = libis_func_rmat_p_clone`, `p_cmp = libis_func_rmat_cmp`, `print = libis_func_print_rmat`。
 @code{.c}
 func_t * result = libis_func_op_rmat_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_rmat_new(void)
{
  func_t *f=libis_func_builtin_new("rmat");
  libis_func_builtin_p(f)->order=FUNC_ORDER_RMAT;
  libis_func_builtin_p(f)->ptype=FUNC_P_RMAT;
  libis_func_builtin_p(f)->p_new=libis_func_rmat_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_rmat_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_rmat_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_rmat_cmp;
  libis_func_builtin_p(f)->print=libis_func_print_rmat;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cmat.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_CMAT`, `ptype = FUNC_P_CMAT`, `p_new = libis_func_cmat_p_new`, `p_del = libis_func_cmat_p_del`, `p_clone = libis_func_cmat_p_clone`, `p_cmp = libis_func_cmat_cmp`, `print = libis_func_print_cmat`.
 @code{.c}
 func_t * result = libis_func_op_cmat_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief cmat の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_CMAT`, `ptype = FUNC_P_CMAT`, `p_new = libis_func_cmat_p_new`, `p_del = libis_func_cmat_p_del`, `p_clone = libis_func_cmat_p_clone`, `p_cmp = libis_func_cmat_cmp`, `print = libis_func_print_cmat`。
 @code{.c}
 func_t * result = libis_func_op_cmat_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_cmat_new(void)
{
  func_t *f=libis_func_builtin_new("cmat");
  libis_func_builtin_p(f)->order=FUNC_ORDER_CMAT;
  libis_func_builtin_p(f)->ptype=FUNC_P_CMAT;
  libis_func_builtin_p(f)->p_new=libis_func_cmat_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_cmat_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_cmat_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_cmat_cmp;
  libis_func_builtin_p(f)->print=libis_func_print_cmat;
  return f;
}

//private//////////////////////////////////////////////



//EOF
