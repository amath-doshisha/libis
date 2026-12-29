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
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_print_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_print_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief print の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_COMMAND`, `eval = func_print_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_print_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_print_new(void)
{
  func_t *f=func_builtin_new("print");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_COMMAND;
  func_builtin_p(f)->eval=func_print_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for evalf.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = func_evalf_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_evalf_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief evalf の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = func_evalf_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_evalf_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_evalf_new(void)
{
  func_t *f=func_builtin_new("evalf");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->eval=func_evalf_eval;
  return f;
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for expand.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = func_expand_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_expand_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief expand の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `eval = func_expand_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_expand_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_expand_new(void)
{
  func_t *f=func_builtin_new("expand");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->eval=func_expand_eval;
  return f;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for gbasis.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `amin = 1`, `amax = 1`, `eval = func_gbasis_eval`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_gbasis_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief gbasis の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `amin = 1`, `amax = 1`, `eval = func_gbasis_eval`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_gbasis_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_gbasis_new(void)
{
  func_t *f=func_builtin_new("gbasis");
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->eval=func_gbasis_eval;
  return f;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for sqrt.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_SQRT`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sqrt_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_sqrt_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief sqrt の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SQRT`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sqrt_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_sqrt_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_sqrt_new(void)
{
  func_t *f=func_builtin_new("sqrt");
  func_builtin_p(f)->order=FUNC_ORDER_SQRT;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_sqrt_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for exp.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_EXP`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_exp_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_exp_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief exp の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_EXP`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_exp_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_exp_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_exp_new(void)
{
  func_t *f=func_builtin_new("exp");
  func_builtin_p(f)->order=FUNC_ORDER_EXP;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_exp_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for log.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_LOG`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_log_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_log_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief log の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_LOG`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_log_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_log_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_log_new(void)
{
  func_t *f=func_builtin_new("log");
  func_builtin_p(f)->order=FUNC_ORDER_LOG;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_log_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for sin.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_SIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sin_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_sin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief sin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sin_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_sin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_sin_new(void)
{
  func_t *f=func_builtin_new("sin");
  func_builtin_p(f)->order=FUNC_ORDER_SIN;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_sin_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cos.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_COS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_cos_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_cos_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief cos の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_cos_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_cos_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_cos_new(void)
{
  func_t *f=func_builtin_new("cos");
  func_builtin_p(f)->order=FUNC_ORDER_COS;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_cos_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for tan.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_TAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_tan_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_tan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief tan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_tan_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_tan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_tan_new(void)
{
  func_t *f=func_builtin_new("tan");
  func_builtin_p(f)->order=FUNC_ORDER_TAN;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_tan_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for asin.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ASIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_asin_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_asin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief asin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ASIN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_asin_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_asin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_asin_new(void)
{
  func_t *f=func_builtin_new("asin");
  func_builtin_p(f)->order=FUNC_ORDER_ASIN;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_asin_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for acos.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ACOS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_acos_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_acos_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief acos の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ACOS`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_acos_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_acos_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_acos_new(void)
{
  func_t *f=func_builtin_new("acos");
  func_builtin_p(f)->order=FUNC_ORDER_ACOS;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_acos_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for atan.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ATAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_atan_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_atan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief atan の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ATAN`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_atan_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_atan_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_atan_new(void)
{
  func_t *f=func_builtin_new("atan");
  func_builtin_p(f)->order=FUNC_ORDER_ATAN;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_atan_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for sinh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_SINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sinh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_sinh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief sinh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_sinh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_sinh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_sinh_new(void)
{
  func_t *f=func_builtin_new("sinh");
  func_builtin_p(f)->order=FUNC_ORDER_SINH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_sinh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cosh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_COSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_cosh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_cosh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief cosh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_cosh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_cosh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_cosh_new(void)
{
  func_t *f=func_builtin_new("cosh");
  func_builtin_p(f)->order=FUNC_ORDER_COSH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_cosh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for tanh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_TANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_tanh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_tanh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief tanh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_tanh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_tanh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_tanh_new(void)
{
  func_t *f=func_builtin_new("tanh");
  func_builtin_p(f)->order=FUNC_ORDER_TANH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_tanh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for asinh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ASINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_asinh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_asinh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief asinh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ASINH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_asinh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_asinh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_asinh_new(void)
{
  func_t *f=func_builtin_new("asinh");
  func_builtin_p(f)->order=FUNC_ORDER_ASINH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_asinh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for acosh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ACOSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_acosh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_acosh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief acosh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ACOSH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_acosh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_acosh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_acosh_new(void)
{
  func_t *f=func_builtin_new("acosh");
  func_builtin_p(f)->order=FUNC_ORDER_ACOSH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_acosh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for atanh.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_ATANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_atanh_eval`, `print = func_print_args`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_atanh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief atanh の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ATANH`, `amin = 1`, `amax = 1`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = func_atanh_eval`, `print = func_print_args`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_atanh_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_atanh_new(void)
{
  func_t *f=func_builtin_new("atanh");
  func_builtin_p(f)->order=FUNC_ORDER_ATANH;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  func_builtin_p(f)->ptype=FUNC_P_POWER;
  func_builtin_p(f)->p_new=func_pow_p_new;
  func_builtin_p(f)->p_del=func_pow_p_del;
  func_builtin_p(f)->p_clone=func_pow_p_clone;
  func_builtin_p(f)->p_cmp=func_power_cmp;
  func_builtin_p(f)->eval=func_atanh_eval;
  func_builtin_p(f)->print=func_print_args;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for ivec.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_IVEC`, `ptype = FUNC_P_IVEC`, `print = func_print_ivec`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_ivec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief ivec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_IVEC`, `ptype = FUNC_P_IVEC`, `print = func_print_ivec`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_ivec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_ivec_new(void)
{
  func_t *f=func_builtin_new("ivec");
  func_builtin_p(f)->order=FUNC_ORDER_IVEC;
  func_builtin_p(f)->ptype=FUNC_P_IVEC;
  func_builtin_p(f)->p_new=func_ivec_p_new;
  func_builtin_p(f)->p_del=func_ivec_p_del;
  func_builtin_p(f)->p_clone=func_ivec_p_clone;
  func_builtin_p(f)->p_cmp=func_ivec_cmp;
  func_builtin_p(f)->print=func_print_ivec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for rvec.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_RVEC`, `ptype = FUNC_P_RVEC`, `print = func_print_rvec`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_rvec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief rvec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_RVEC`, `ptype = FUNC_P_RVEC`, `print = func_print_rvec`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_rvec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_rvec_new(void)
{
  func_t *f=func_builtin_new("rvec");
  func_builtin_p(f)->order=FUNC_ORDER_RVEC;
  func_builtin_p(f)->ptype=FUNC_P_RVEC;
  func_builtin_p(f)->p_new=func_rvec_p_new;
  func_builtin_p(f)->p_del=func_rvec_p_del;
  func_builtin_p(f)->p_clone=func_rvec_p_clone;
  func_builtin_p(f)->p_cmp=func_rvec_cmp;
  func_builtin_p(f)->print=func_print_rvec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cvec.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_CVEC`, `ptype = FUNC_P_CVEC`, `print = func_print_cvec`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_cvec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief cvec の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_CVEC`, `ptype = FUNC_P_CVEC`, `print = func_print_cvec`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_cvec_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_cvec_new(void)
{
  func_t *f=func_builtin_new("cvec");
  func_builtin_p(f)->order=FUNC_ORDER_CVEC;
  func_builtin_p(f)->ptype=FUNC_P_CVEC;
  func_builtin_p(f)->p_new=func_cvec_p_new;
  func_builtin_p(f)->p_del=func_cvec_p_del;
  func_builtin_p(f)->p_clone=func_cvec_p_clone;
  func_builtin_p(f)->p_cmp=func_cvec_cmp;
  func_builtin_p(f)->print=func_print_cvec;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for rmat.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_RMAT`, `ptype = FUNC_P_RMAT`, `print = func_print_rmat`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_rmat_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief rmat の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_RMAT`, `ptype = FUNC_P_RMAT`, `print = func_print_rmat`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_rmat_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_rmat_new(void)
{
  func_t *f=func_builtin_new("rmat");
  func_builtin_p(f)->order=FUNC_ORDER_RMAT;
  func_builtin_p(f)->ptype=FUNC_P_RMAT;
  func_builtin_p(f)->p_new=func_rmat_p_new;
  func_builtin_p(f)->p_del=func_rmat_p_del;
  func_builtin_p(f)->p_clone=func_rmat_p_clone;
  func_builtin_p(f)->p_cmp=func_rmat_cmp;
  func_builtin_p(f)->print=func_print_rmat;
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for cmat.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_CMAT`, `ptype = FUNC_P_CMAT`, `print = func_print_cmat`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_cmat_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief cmat の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_CMAT`, `ptype = FUNC_P_CMAT`, `print = func_print_cmat`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_cmat_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_cmat_new(void)
{
  func_t *f=func_builtin_new("cmat");
  func_builtin_p(f)->order=FUNC_ORDER_CMAT;
  func_builtin_p(f)->ptype=FUNC_P_CMAT;
  func_builtin_p(f)->p_new=func_cmat_p_new;
  func_builtin_p(f)->p_del=func_cmat_p_del;
  func_builtin_p(f)->p_clone=func_cmat_p_clone;
  func_builtin_p(f)->p_cmp=func_cmat_cmp;
  func_builtin_p(f)->print=func_print_cmat;
  return f;
}

//private//////////////////////////////////////////////



//EOF
