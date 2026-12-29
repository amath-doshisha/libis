/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#define FR(F) libis_func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Print both components in parentheses with up to five significant digits per component.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_print_complex(f);
 @endcode
 @see mpfr_printf(), libis_func_complex_p()
 @else
 @brief 実部と虚部をそれぞれ有効数字 5 桁まで表示し、全体を丸括弧で囲む。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_print_complex(f);
 @endcode
 @see mpfr_printf(), libis_func_complex_p()
 @endif
 */
void libis_func_print_complex(func_t *f)
{
  mpfr_printf("(%.5Rg%+.5Rg*I)",C_R(libis_func_complex_p(f)),C_I(libis_func_complex_p(f)));
}

////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the complex number payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_complex_p_new(f);
 @endcode
 @see libis_func_complex_p_del(), libis_callocate()
 @else
 @brief f の複素数データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_complex_p_new(f);
 @endcode
 @see libis_func_complex_p_del(), libis_callocate()
 @endif
 */
void libis_func_complex_p_new(func_t *f)
{
  if(f->p.cm!=NULL){ libis_func_complex_p_del(f); }
  f->ptype=FUNC_P_COMPLEX;
  f->p.cm=libis_callocate();
}

/**
 @if en
 @brief Release the complex number payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_complex_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_cmfree()
 @else
 @brief f の複素数データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_complex_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_cmfree()
 @endif
 */
void libis_func_complex_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG1("libis_func_complex_p_del",f); }
  if(f->p.cm!=NULL){
    f->p.cm=libis_cmfree(f->p.cm);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the complex number payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_complex_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_complex_p_del(), libis_callocate_clone()
 @else
 @brief g の複素数データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_complex_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_complex_p_del(), libis_callocate_clone()
 @endif
 */
void libis_func_complex_p_clone(func_t *f, func_t *g)
{
  if(f==g) return;
  if(libis_func_ptype(g)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG2("libis_func_complex_p_clone",f,g); }
  if(f->p.cm!=NULL){ libis_func_complex_p_del(f); }
  f->ptype=FUNC_P_COMPLEX;
  f->p.cm=libis_callocate_clone(g->p.cm);
}

/**
 @if en
 @brief Access the complex payload.
 @param[in] f Expression node f.
 @return Borrowed cmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 cmulti * result = libis_func_complex_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 多倍長複素数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する cmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 cmulti * result = libis_func_complex_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
cmulti *libis_func_complex_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_COMPLEX){ FUNC_ERROR_ARG1("libis_func_complex_p",f); }
  return f->p.cm;
}

//////////////////////////////////////////////

/**
 @if en
 @brief Simplify a real or complex node. Special values become constants and finite values with zero imaginary part reduce to real expressions.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_eval(f);
 @endcode
 @see libis_func_is_real(), libis_func_is_complex(), libis_cis_nan(), libis_func_del(), libis_cis_inf()
 @else
 @brief 実数または複素数ノードを簡約する。特殊値は定数とし、虚部が零の有限値は実数式とする。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_eval(f);
 @endcode
 @see libis_func_is_real(), libis_func_is_complex(), libis_cis_nan(), libis_func_del(), libis_cis_inf()
 @endif
 */
func_t *libis_func_complex_eval(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_real(f))      { return libis_func_real_eval(f); }
  else if(!libis_func_is_complex(f))  { FUNC_ERROR_ARG1("libis_func_complex_eval",f); }
  else if(libis_cis_nan(f->p.cm))     { f=libis_func_del(f); return libis_func_nan(); }
  else if(libis_cis_inf(f->p.cm))     { f=libis_func_del(f); return libis_func_inf(); }
  else if(!libis_cis_number(f->p.cm)) { f=libis_func_del(f); return libis_func_nan(); }
  else if(libis_cis_zero(f->p.cm))    { f=libis_func_del(f); return libis_func_zero(); }
  else if(libis_eq_cd(f->p.cm,1))     { f=libis_func_del(f); return libis_func_one(); }
  else if(libis_cis_real(f->p.cm)){
    g=libis_func_real_rmulti(C_R(f->p.cm));
    f=libis_func_del(f);
    return g;
  }
  return f;
}

///////////////////////////////////////////

static char *__func_complex="@C";

/**
 @if en
 @brief Create an expression holding a complex number.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_complex();
 @endcode
 @see func_complex.c
 @else
 @brief 複素数を格納する式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_complex();
 @endcode
 @see func_complex.c
 @endif
 */
func_t *libis_func_complex(void)
{
  return libis_func_new(__func_complex);
}

/**
 @if en
 @brief Copy x into a complex expression.
 @param[in] x Input value copied at the destination precision. Ownership stays with the caller.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_cmulti(x);
 @endcode
 @see libis_func_new(), libis_cset_c()
 @else
 @brief x の値を複素数の式に複製する。
 @param[in] x 格納先の精度で複製する入力値。所有権は呼出側に残る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_cmulti(x);
 @endcode
 @see libis_func_new(), libis_cset_c()
 @endif
 */
func_t *libis_func_complex_cmulti(cmulti *x)
{
  func_t *f=NULL;
  f=libis_func_new(__func_complex);
  libis_cset_c(f->p.cm,x);
  return f;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct the imaginary unit.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_i();
 @endcode
 @see libis_func_complex(), libis_cset_dd(), libis_func_complex_p()
 @else
 @brief 虚数単位を表す式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_i();
 @endcode
 @see libis_func_complex(), libis_cset_dd(), libis_func_complex_p()
 @endif
 */
func_t *libis_func_complex_i(void)
{
  func_t *f=NULL;
  f=libis_func_complex();
  libis_cset_dd(libis_func_complex_p(f),0,1);
  return f;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (complex add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_add(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cadd_cc()
 @else
 @brief `f1 + f2` を計算（多倍長複素数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_add(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cadd_cc()
 @endif
 */
func_t *libis_func_complex_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_complex(f1) || !libis_func_in_complex(f2)){ FUNC_ERROR_ARG2("libis_func_complex_add",f1,f2); }
  a=libis_func_complex_cast(FR(f1));
  b=libis_func_complex_cast(FR(f2));
  if(!libis_func_is_complex(a) || !libis_func_is_complex(b)){ FUNC_ERROR_ARG2("libis_func_complex_add",f1,f2); }
  f=libis_func_complex();
  libis_cadd_cc(libis_func_complex_p(f),libis_func_complex_p(a),libis_func_complex_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 - f2` (complex sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_sub(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_csub_cc()
 @else
 @brief `f1 - f2` を計算（多倍長複素数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_sub(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_csub_cc()
 @endif
 */
func_t *libis_func_complex_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_complex(f1) || !libis_func_in_complex(f2)){ FUNC_ERROR_ARG2("libis_func_complex_sub",f1,f2); }
  a=libis_func_complex_cast(FR(f1));
  b=libis_func_complex_cast(FR(f2));
  if(!libis_func_is_complex(a) || !libis_func_is_complex(b)){ FUNC_ERROR_ARG2("libis_func_complex_sub",f1,f2); }
  f=libis_func_complex();
  libis_csub_cc(libis_func_complex_p(f),libis_func_complex_p(a),libis_func_complex_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 * f2` (complex mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_mul(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cmul_cc()
 @else
 @brief `f1 * f2` を計算（多倍長複素数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_mul(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cmul_cc()
 @endif
 */
func_t *libis_func_complex_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_complex(f1) || !libis_func_in_complex(f2)){ FUNC_ERROR_ARG2("libis_func_complex_mul",f1,f2); }
  a=libis_func_complex_cast(FR(f1));
  b=libis_func_complex_cast(FR(f2));
  if(!libis_func_is_complex(a) || !libis_func_is_complex(b)){ FUNC_ERROR_ARG2("libis_func_complex_mul",f1,f2); }
  f=libis_func_complex();
  libis_cmul_cc(libis_func_complex_p(f),libis_func_complex_p(a),libis_func_complex_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 / f2` (complex div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_div(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cdiv_cc()
 @else
 @brief `f1 / f2` を計算（多倍長複素数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_div(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cdiv_cc()
 @endif
 */
func_t *libis_func_complex_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_complex(f1) || !libis_func_in_complex(f2)){ FUNC_ERROR_ARG2("libis_func_complex_div",f1,f2); }
  a=libis_func_complex_cast(FR(f1));
  b=libis_func_complex_cast(FR(f2));
  if(!libis_func_is_complex(a) || !libis_func_is_complex(b)){ FUNC_ERROR_ARG2("libis_func_complex_div",f1,f2); }
  f=libis_func_complex();
  libis_cdiv_cc(libis_func_complex_p(f),libis_func_complex_p(a),libis_func_complex_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 ^ f2` (complex pow).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_pow(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cpow_cc()
 @else
 @brief `f1 ^ f2` を計算（多倍長複素数・べき）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_pow(f1, f2);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cpow_cc()
 @endif
 */
func_t *libis_func_complex_pow(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_complex(f1) || !libis_func_in_complex(f2)){ FUNC_ERROR_ARG2("libis_func_complex_pow",f1,f2); }
  a=libis_func_complex_cast(FR(f1));
  b=libis_func_complex_cast(FR(f2));
  if(!libis_func_is_complex(a) || !libis_func_is_complex(b)){ FUNC_ERROR_ARG2("libis_func_complex_pow",f1,f2); }
  f=libis_func_complex();
  libis_cpow_cc(libis_func_complex_p(f),libis_func_complex_p(a),libis_func_complex_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Compute the reciprocal of the complex number.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_inv(f1);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cinv_c()
 @else
 @brief 複素数の逆数を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_inv(f1);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cinv_c()
 @endif
 */
func_t *libis_func_complex_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!libis_func_in_complex(f1)){ FUNC_ERROR_ARG1("libis_func_complex_inv",f1); }
  a=libis_func_complex_cast(FR(f1));
  if(!libis_func_is_complex(a)){ FUNC_ERROR_ARG1("libis_func_complex_inv",f1); }
  f=libis_func_complex();
  libis_cinv_c(libis_func_complex_p(f),libis_func_complex_p(a));
  f1=libis_func_del(f1);
  a=libis_func_del(a);
  return libis_func_complex_eval(f);
}

/**
 @if en
 @brief Raise the complex number to an integer power.
 @param[in] f1 Transfer one owned reference.
 @param[in] p Signed integer exponent.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_pow_n(f1, p);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cpow_ci()
 @else
 @brief 複素数の整数乗を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] p 整数の指数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_pow_n(f1, p);
 @endcode
 @see libis_func_in_complex(), libis_func_complex_cast(), libis_func_is_complex(), libis_func_complex(), libis_cpow_ci()
 @endif
 */
func_t *libis_func_complex_pow_n(func_t *f1, int p)
{
  func_t *f=NULL,*a=NULL;
  if(!libis_func_in_complex(f1)){ FUNC_ERROR_ARG1("libis_func_complex_pow_n",f1); }
  a=libis_func_complex_cast(FR(f1));
  if(!libis_func_is_complex(a)){ FUNC_ERROR_ARG1("libis_func_complex_pow_n",f1); }
  f=libis_func_complex();
  libis_cpow_ci(libis_func_complex_p(f),libis_func_complex_p(a),p);
  f1=libis_func_del(f1);
  a=libis_func_del(a);
  return libis_func_complex_eval(f);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare complex operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Signed comparison. Compare two real inputs as reals, otherwise use the order selected for libis_cmp_cc().
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 int result = libis_func_complex_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_complex_cast(), libis_cmp_cc()
 @else
 @brief 多倍長複素数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 両方とも実数なら実数として、それ以外なら libis_cmp_cc() の設定に従って比較し、負、0、正の値を返す。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 int result = libis_func_complex_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_complex_cast(), libis_cmp_cc()
 @endif
 */
int libis_func_complex_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if     (libis_func_in_bigint(f) && libis_func_in_bigint(g)){ return libis_func_bigint_cmp(f,g); }
  else if(libis_func_in_real(f)   && libis_func_in_real(g))  { return libis_func_real_cmp(f,g); }
  if(!libis_func_in_complex(f) || !libis_func_in_complex(g)){ FUNC_ERROR_ARG2("libis_func_complex_cmp",f,g); }
  a=libis_func_complex_cast(FR(f));
  b=libis_func_complex_cast(FR(g));
  value=libis_cmp_cc(libis_func_complex_p(a),libis_func_complex_p(b));
  a=libis_func_del(a);
  b=libis_func_del(b);
  return value;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Convert the expression to a complex number node.
 @param[in] g Transfer one owned reference.
 @return A complex node for inputs accepted by libis_func_in_complex(), nan or inf. Otherwise NULL. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_complex_cast(g);
 @endcode
 @see libis_func_is(), libis_func_complex(), libis_cset_nan(), libis_func_complex_p(), libis_cset_inf()
 @else
 @brief 式を複素数ノードに変換する。
 @param[in] g 所有する参照を一つ渡す。
 @return libis_func_in_complex() が認める入力と nan、inf には複素数ノードを返す。その他は NULL。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_complex_cast(g);
 @endcode
 @see libis_func_is(), libis_func_complex(), libis_cset_nan(), libis_func_complex_p(), libis_cset_inf()
 @endif
 */
func_t *libis_func_complex_cast(func_t *g)
{
  func_t *f=NULL;
  if     (libis_func_is(g,"nan"))  { f=libis_func_complex(); libis_cset_nan(libis_func_complex_p(f)); }
  else if(libis_func_is(g,"inf"))  { f=libis_func_complex(); libis_cset_inf(libis_func_complex_p(f),0,0); }
  else if(libis_func_is_zero(g))   { f=libis_func_complex(); libis_cset_zero(libis_func_complex_p(f)); }
  else if(libis_func_is_one(g))    { f=libis_func_complex(); libis_cset_one(libis_func_complex_p(f)); }
  else if(libis_func_is_bigint(g)) { f=libis_func_complex(); libis_cset_zero(libis_func_complex_p(f)); libis_bigint_get_rmulti(C_R(libis_func_complex_p(f)),libis_func_bigint_p(g)); }
  else if(libis_func_is_real(g))   { f=libis_func_complex(); libis_cset_r(libis_func_complex_p(f),libis_func_real_p(g)); }
  else if(libis_func_is_complex(g)){ f=FR(g); }
  g=libis_func_del(g);
  return f;
}

///////////////////////////////////////////

/**
 @if en
 @brief Test for complex.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_complex(f);
 @endcode
 @see func_complex.c
 @else
 @brief 多倍長複素数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_complex(f);
 @endcode
 @see func_complex.c
 @endif
 */
int libis_func_is_complex(func_t *f)
{
  return libis_func_is(f,__func_complex);
}

/**
 @if en
 @brief Test for a complex node or a value accepted by libis_func_in_real().
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_in_complex(f);
 @endcode
 @see libis_func_is_complex(), libis_func_in_real()
 @else
 @brief 複素数ノードまたは libis_func_in_real() が受け付ける値かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_in_complex(f);
 @endcode
 @see libis_func_is_complex(), libis_func_in_real()
 @endif
 */
int libis_func_in_complex(func_t *f)
{
  return (f!=NULL && (libis_func_is_complex(f) || libis_func_in_real(f)));
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for complex.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_COMPLEX`, `type = FUNC_SCALAR`, `ptype = FUNC_P_COMPLEX`, `eval = libis_func_complex_eval`, `print = libis_func_print_complex`. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_op_complex_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief complex の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_COMPLEX`, `type = FUNC_SCALAR`, `ptype = FUNC_P_COMPLEX`, `eval = libis_func_complex_eval`, `print = libis_func_print_complex`。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_op_complex_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_complex_new(void)
{
  func_t *f=libis_func_builtin_new(__func_complex);
  libis_func_builtin_p(f)->order=FUNC_ORDER_COMPLEX;
  libis_func_builtin_p(f)->type=FUNC_SCALAR;
  libis_func_builtin_p(f)->ptype=FUNC_P_COMPLEX;
  libis_func_builtin_p(f)->p_new=libis_func_complex_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_complex_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_complex_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_complex_cmp;
  libis_func_builtin_p(f)->eval=libis_func_complex_eval;
  libis_func_builtin_p(f)->print=libis_func_print_complex;
  return f;
}

//EOF
