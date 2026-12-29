/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#define FR(F) func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print complex.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_print_complex(f);
 @endcode
 @see mpfr_printf(), func_complex_p()
 @else
 @brief 数式処理の表示・多倍長複素数。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_print_complex(f);
 @endcode
 @see mpfr_printf(), func_complex_p()
 @endif
 */
void func_print_complex(func_t *f)
{
  mpfr_printf("(%.5Rg%+.5Rg*I)",C_R(func_complex_p(f)),C_I(func_complex_p(f)));
}

////////////////////////////////////////////////

/**
 @if en
 @brief Construct complex p.
 @param[in,out] f Expression to update.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_complex_p_new(f);
 @endcode
 @see func_complex_p_del(), callocate()
 @else
 @brief 多倍長複素数・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_complex_p_new(f);
 @endcode
 @see func_complex_p_del(), callocate()
 @endif
 */
void func_complex_p_new(func_t *f)
{
  if(f->p.cm!=NULL){ func_complex_p_del(f); }
  f->ptype=FUNC_P_COMPLEX;
  f->p.cm=callocate();
}

/**
 @if en
 @brief Symbolic expressions: complex p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_complex_p_del(f);
 @endcode
 @see func_ptype(), cmfree()
 @else
 @brief 数式処理の多倍長複素数・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_complex_p_del(f);
 @endcode
 @see func_ptype(), cmfree()
 @endif
 */
void func_complex_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG1("func_complex_p_del",f); }
  if(f->p.cm!=NULL){
    f->p.cm=cmfree(f->p.cm);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: complex p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_complex_p_clone(f, g);
 @endcode
 @see func_ptype(), func_complex_p_del(), callocate_clone()
 @else
 @brief 数式処理の多倍長複素数・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_complex_p_clone(f, g);
 @endcode
 @see func_ptype(), func_complex_p_del(), callocate_clone()
 @endif
 */
void func_complex_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG2("func_complex_p_clone",f,g); }
  if(f->p.cm!=NULL){ func_complex_p_del(f); }
  f->ptype=FUNC_P_COMPLEX;
  f->p.cm=callocate_clone(g->p.cm);
}

/**
 @if en
 @brief Access the complex payload.
 @param[in] f Expression node f.
 @return Borrowed cmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f->p.cm`.
 @code{.c}
 cmulti * result = func_complex_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 多倍長複素数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する cmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f->p.cm`。
 @code{.c}
 cmulti * result = func_complex_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
cmulti *func_complex_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG1("func_complex_p",f); }
  return f->p.cm;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify complex.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = func_complex_eval(f);
 @endcode
 @see func_is_real(), func_is_complex(), cis_nan(), func_del(), cis_inf()
 @else
 @brief 多倍長複素数を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = func_complex_eval(f);
 @endcode
 @see func_is_real(), func_is_complex(), cis_nan(), func_del(), cis_inf()
 @endif
 */
func_t *func_complex_eval(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_real(f))      { return func_real_eval(f); }
  else if(!func_is_complex(f))  { FUNC_ERROR_ARG1("func_complex_eval",f); }
  else if(cis_nan(f->p.cm))     { f=func_del(f); return func_nan(); }
  else if(cis_inf(f->p.cm))     { f=func_del(f); return func_inf(); }
  else if(!cis_number(f->p.cm)) { f=func_del(f); return func_nan(); }
  else if(cis_zero(f->p.cm))    { f=func_del(f); return func_zero(); }
  else if(eq_cd(f->p.cm,1))     { f=func_del(f); return func_one(); }
  else if(cis_real(f->p.cm)){
    g=func_real_rmulti(C_R(f->p.cm));
    f=func_del(f);
    return g;
  }
  return f;
}

///////////////////////////////////////////

static char *__func_complex="@C";

/**
 @if en
 @brief Symbolic expressions: complex.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_complex)`.
 @code{.c}
 func_t * result = func_complex();
 @endcode
 @see func_complex.c
 @else
 @brief 数式処理の多倍長複素数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_complex)`。
 @code{.c}
 func_t * result = func_complex();
 @endcode
 @see func_complex.c
 @endif
 */
func_t *func_complex(void)
{
  return func_new(__func_complex);
}

/**
 @if en
 @brief Symbolic expressions: complex cmulti.
 @param[in] x Argument `cmulti *x`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_complex_cmulti(x);
 @endcode
 @see func_new(), cset_c()
 @else
 @brief 数式処理の多倍長複素数・多倍長複素数。
 @param[in] x 引数 x（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_complex_cmulti(x);
 @endcode
 @see func_new(), cset_c()
 @endif
 */
func_t *func_complex_cmulti(cmulti *x)
{
  func_t *f=NULL;
  f=func_new(__func_complex);
  cset_c(f->p.cm,x);
  return f;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: complex i.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_complex_i();
 @endcode
 @see func_complex(), cset_dd(), func_complex_p()
 @else
 @brief 数式処理の多倍長複素数・虚数単位。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_complex_i();
 @endcode
 @see func_complex(), cset_dd(), func_complex_p()
 @endif
 */
func_t *func_complex_i(void)
{
  func_t *f=NULL;
  f=func_complex();
  cset_dd(func_complex_p(f),0,1);
  return f;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (complex add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_add(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cadd_cc()
 @else
 @brief `f1 + f2` を計算（多倍長複素数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_add(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cadd_cc()
 @endif
 */
func_t *func_complex_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_complex(f1) || !func_in_complex(f2)){ FUNC_ERROR_ARG2("func_complex_add",f1,f2); }
  a=func_complex_cast(FR(f1));
  b=func_complex_cast(FR(f2));
  if(!func_is_complex(a) || !func_is_complex(b)){ FUNC_ERROR_ARG2("func_complex_add",f1,f2); }
  f=func_complex();
  cadd_cc(func_complex_p(f),func_complex_p(a),func_complex_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 - f2` (complex sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_sub(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), csub_cc()
 @else
 @brief `f1 - f2` を計算（多倍長複素数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_sub(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), csub_cc()
 @endif
 */
func_t *func_complex_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_complex(f1) || !func_in_complex(f2)){ FUNC_ERROR_ARG2("func_complex_sub",f1,f2); }
  a=func_complex_cast(FR(f1));
  b=func_complex_cast(FR(f2));
  if(!func_is_complex(a) || !func_is_complex(b)){ FUNC_ERROR_ARG2("func_complex_sub",f1,f2); }
  f=func_complex();
  csub_cc(func_complex_p(f),func_complex_p(a),func_complex_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 * f2` (complex mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_mul(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cmul_cc()
 @else
 @brief `f1 * f2` を計算（多倍長複素数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_mul(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cmul_cc()
 @endif
 */
func_t *func_complex_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_complex(f1) || !func_in_complex(f2)){ FUNC_ERROR_ARG2("func_complex_mul",f1,f2); }
  a=func_complex_cast(FR(f1));
  b=func_complex_cast(FR(f2));
  if(!func_is_complex(a) || !func_is_complex(b)){ FUNC_ERROR_ARG2("func_complex_mul",f1,f2); }
  f=func_complex();
  cmul_cc(func_complex_p(f),func_complex_p(a),func_complex_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 / f2` (complex div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_div(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cdiv_cc()
 @else
 @brief `f1 / f2` を計算（多倍長複素数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_div(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cdiv_cc()
 @endif
 */
func_t *func_complex_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_complex(f1) || !func_in_complex(f2)){ FUNC_ERROR_ARG2("func_complex_div",f1,f2); }
  a=func_complex_cast(FR(f1));
  b=func_complex_cast(FR(f2));
  if(!func_is_complex(a) || !func_is_complex(b)){ FUNC_ERROR_ARG2("func_complex_div",f1,f2); }
  f=func_complex();
  cdiv_cc(func_complex_p(f),func_complex_p(a),func_complex_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 ^ f2` (complex pow).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_pow(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cpow_cc()
 @else
 @brief `f1 ^ f2` を計算（多倍長複素数・べき）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_pow(f1, f2);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cpow_cc()
 @endif
 */
func_t *func_complex_pow(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_complex(f1) || !func_in_complex(f2)){ FUNC_ERROR_ARG2("func_complex_pow",f1,f2); }
  a=func_complex_cast(FR(f1));
  b=func_complex_cast(FR(f2));
  if(!func_is_complex(a) || !func_is_complex(b)){ FUNC_ERROR_ARG2("func_complex_pow",f1,f2); }
  f=func_complex();
  cpow_cc(func_complex_p(f),func_complex_p(a),func_complex_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Symbolic expressions: complex inv.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_inv(f1);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cinv_c()
 @else
 @brief 数式処理の多倍長複素数・逆数。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_inv(f1);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cinv_c()
 @endif
 */
func_t *func_complex_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!func_in_complex(f1)){ FUNC_ERROR_ARG1("func_complex_inv",f1); }
  a=func_complex_cast(FR(f1));
  if(!func_is_complex(a)){ FUNC_ERROR_ARG1("func_complex_inv",f1); }
  f=func_complex();
  cinv_c(func_complex_p(f),func_complex_p(a));
  f1=func_del(f1);
  a=func_del(a);
  return func_complex_eval(f);
}

/**
 @if en
 @brief Symbolic expressions: complex pow n.
 @param[in] f1 Transfer one owned reference.
 @param[in] p Argument `int p`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_eval(f)`.
 @code{.c}
 func_t * result = func_complex_pow_n(f1, p);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cpow_ci()
 @else
 @brief 数式処理の多倍長複素数・べき・整数指数。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] p 引数 p（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_eval(f)`。
 @code{.c}
 func_t * result = func_complex_pow_n(f1, p);
 @endcode
 @see func_in_complex(), func_complex_cast(), func_is_complex(), func_complex(), cpow_ci()
 @endif
 */
func_t *func_complex_pow_n(func_t *f1, int p)
{
  func_t *f=NULL,*a=NULL;
  if(!func_in_complex(f1)){ FUNC_ERROR_ARG1("func_complex_pow_n",f1); }
  a=func_complex_cast(FR(f1));
  if(!func_is_complex(a)){ FUNC_ERROR_ARG1("func_complex_pow_n",f1); }
  f=func_complex();
  cpow_ci(func_complex_p(f),func_complex_p(a),p);
  f1=func_del(f1);
  a=func_del(a);
  return func_complex_eval(f);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare complex operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_bigint_cmp(f,g)`, `func_real_cmp(f,g)`, `value`.
 @code{.c}
 int result = func_complex_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_in_complex(), func_complex_cast(), cmp_cc()
 @else
 @brief 多倍長複素数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_bigint_cmp(f,g)`, `func_real_cmp(f,g)`, `value`。
 @code{.c}
 int result = func_complex_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_in_complex(), func_complex_cast(), cmp_cc()
 @endif
 */
int func_complex_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if     (func_in_bigint(f) && func_in_bigint(g)){ return func_bigint_cmp(f,g); }
  else if(func_in_real(f)   && func_in_real(g))  { return func_real_cmp(f,g); }
  if(!func_in_complex(f) || !func_in_complex(g)){ FUNC_ERROR_ARG2("func_complex_cmp",f,g); }
  a=func_complex_cast(FR(f));
  b=func_complex_cast(FR(g));
  value=cmp_cc(func_complex_p(a),func_complex_p(b));
  a=func_del(a);
  b=func_del(b);
  return value;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: complex cast.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_complex_cast(g);
 @endcode
 @see func_is(), func_complex(), cset_nan(), func_complex_p(), cset_inf()
 @else
 @brief 数式処理の多倍長複素数・型変換。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_complex_cast(g);
 @endcode
 @see func_is(), func_complex(), cset_nan(), func_complex_p(), cset_inf()
 @endif
 */
func_t *func_complex_cast(func_t *g)
{
  func_t *f=NULL;
  if     (func_is(g,"nan"))  { f=func_complex(); cset_nan(func_complex_p(f)); }
  else if(func_is(g,"inf"))  { f=func_complex(); cset_inf(func_complex_p(f),0,0); }
  else if(func_is_zero(g))   { f=func_complex(); cset_zero(func_complex_p(f)); }
  else if(func_is_one(g))    { f=func_complex(); cset_one(func_complex_p(f)); }
  else if(func_is_bigint(g)) { f=func_complex(); cset_zero(func_complex_p(f)); bigint_get_rmulti(C_R(func_complex_p(f)),func_bigint_p(g)); }
  else if(func_is_real(g))   { f=func_complex(); cset_r(func_complex_p(f),func_real_p(g)); }
  else if(func_is_complex(g)){ f=FR(g); }
  g=func_del(g);
  return f;
}

///////////////////////////////////////////

/**
 @if en
 @brief Test for complex.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_complex)`.
 @code{.c}
 int result = func_is_complex(f);
 @endcode
 @see func_complex.c
 @else
 @brief 多倍長複素数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_complex)`。
 @code{.c}
 int result = func_is_complex(f);
 @endcode
 @see func_complex.c
 @endif
 */
int func_is_complex(func_t *f)
{
  return func_is(f,__func_complex);
}

/**
 @if en
 @brief Symbolic expressions: in complex.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(f!=NULL&&(func_is_complex(f)||func_in_real(f)))`.
 @code{.c}
 int result = func_in_complex(f);
 @endcode
 @see func_is_complex(), func_in_real()
 @else
 @brief 数式処理の型変換可否・多倍長複素数。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(f!=NULL&&(func_is_complex(f)||func_in_real(f)))`。
 @code{.c}
 int result = func_in_complex(f);
 @endcode
 @see func_is_complex(), func_in_real()
 @endif
 */
int func_in_complex(func_t *f)
{
  return (f!=NULL && (func_is_complex(f) || func_in_real(f)));
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for complex.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_COMPLEX`, `type = FUNC_SCALAR`, `ptype = FUNC_P_COMPLEX`, `eval = func_complex_eval`, `print = func_print_complex`. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_complex_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief complex の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COMPLEX`, `type = FUNC_SCALAR`, `ptype = FUNC_P_COMPLEX`, `eval = func_complex_eval`, `print = func_print_complex`。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_complex_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_complex_new(void)
{
  func_t *f=func_builtin_new(__func_complex);
  func_builtin_p(f)->order=FUNC_ORDER_COMPLEX;
  func_builtin_p(f)->type=FUNC_SCALAR;
  func_builtin_p(f)->ptype=FUNC_P_COMPLEX;
  func_builtin_p(f)->p_new=func_complex_p_new;
  func_builtin_p(f)->p_del=func_complex_p_del;
  func_builtin_p(f)->p_clone=func_complex_p_clone;
  func_builtin_p(f)->p_cmp=func_complex_cmp;
  func_builtin_p(f)->eval=func_complex_eval;
  func_builtin_p(f)->print=func_print_complex;
  return f;
}

//EOF
