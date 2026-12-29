/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

/**
 @if en
 @brief Parse real syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding. Return expressions include `g`.
 @code{.c}
 func_t * result = func_real_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_real_str()
 @else
 @brief 多倍長実数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_real_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_real_str()
 @endif
 */
func_t *func_real_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if     (str_match(func_strings_at(f,0),"^%p?%d+.%d*$",NULL,NULL))        { g=func_real_str(func_strings_at(f,0)); }
    else if(str_match(func_strings_at(f,0),"^%p?%d*.%d+$",NULL,NULL))        { g=func_real_str(func_strings_at(f,0)); }
    else if(str_match(func_strings_at(f,0),"^%p?%d+.?%d*e%p?%d+$",NULL,NULL)){ g=func_real_str(func_strings_at(f,0)); }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  return g;
}

////////////////////////////////////////////////

/**
 @if en
 @brief Print the real representation.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_real_print(f);
 @endcode
 @see rget_sgn(), func_real_p(), mpfr_printf()
 @else
 @brief 多倍長実数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_real_print(f);
 @endcode
 @see rget_sgn(), func_real_p(), mpfr_printf()
 @endif
 */
void func_real_print(func_t *f)
{
  if(rget_sgn(func_real_p(f))<0){
    mpfr_printf("(%.5Rg)",func_real_p(f));
  }else{
    mpfr_printf("(%.5Rg)",func_real_p(f));
  }
}

////////////////////////////////////////////////

/**
 @if en
 @brief Construct real p.
 @param[in,out] f Expression to update.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_real_p_new(f);
 @endcode
 @see func_real_p_del(), rallocate()
 @else
 @brief 多倍長実数・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_real_p_new(f);
 @endcode
 @see func_real_p_del(), rallocate()
 @endif
 */
void func_real_p_new(func_t *f)
{
  if(f->p.rm!=NULL){ func_real_p_del(f); }
  f->ptype=FUNC_P_REAL;
  f->p.rm=rallocate();
}

/**
 @if en
 @brief Symbolic expressions: real p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_real_p_del(f);
 @endcode
 @see func_ptype(), rmfree()
 @else
 @brief 数式処理の多倍長実数・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_real_p_del(f);
 @endcode
 @see func_ptype(), rmfree()
 @endif
 */
void func_real_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_REAL){ FUNC_ERROR_ARG1("func_real_p_del",f); }
  if(f->p.rm!=NULL){
    f->ptype=FUNC_P_NULL;
    f->p.rm=rmfree(f->p.rm);
  }
}

/**
 @if en
 @brief Symbolic expressions: real p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_real_p_clone(f, g);
 @endcode
 @see func_ptype(), func_real_p_del(), rallocate_clone()
 @else
 @brief 数式処理の多倍長実数・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_real_p_clone(f, g);
 @endcode
 @see func_ptype(), func_real_p_del(), rallocate_clone()
 @endif
 */
void func_real_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_REAL){ FUNC_ERROR_ARG2("func_real_p_clone",f,g); }
  if(f->p.rm!=NULL){ func_real_p_del(f); }
  f->ptype=FUNC_P_REAL;
  f->p.rm=rallocate_clone(g->p.rm);
}

/**
 @if en
 @brief Access the real payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f->p.rm`.
 @code{.c}
 rmulti * result = func_real_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 多倍長実数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f->p.rm`。
 @code{.c}
 rmulti * result = func_real_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
rmulti *func_real_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_REAL){ FUNC_ERROR_ARG1("func_real_p",f); }
  return f->p.rm;
}

//////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify real.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = func_real_eval(f);
 @endcode
 @see func_is_real(), ris_nan(), func_real_p(), func_del(), ris_inf()
 @else
 @brief 多倍長実数を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = func_real_eval(f);
 @endcode
 @see func_is_real(), ris_nan(), func_real_p(), func_del(), ris_inf()
 @endif
 */
func_t *func_real_eval(func_t *f)
{
  if     (!func_is_real(f))           { FUNC_ERROR_ARG1("func_real_eval",f); }
  else if(ris_nan(func_real_p(f)))    { f=func_del(f); return func_nan(); }
  else if(ris_inf(func_real_p(f)))    { f=func_del(f); return func_inf(); }
  else if(!ris_number(func_real_p(f))){ f=func_del(f); return func_nan(); }
  else if(ris_zero(func_real_p(f)))   { f=func_del(f); return func_zero(); }
  else if(eq_rd(func_real_p(f),1))    { f=func_del(f); return func_one(); }
  return f;
}


//////////////////////////////////////////////////

static char *__func_real="@R";

/**
 @if en
 @brief Symbolic expressions: real.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_real)`.
 @code{.c}
 func_t * result = func_real();
 @endcode
 @see func_real.c
 @else
 @brief 数式処理の多倍長実数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_real)`。
 @code{.c}
 func_t * result = func_real();
 @endcode
 @see func_real.c
 @endif
 */
func_t *func_real(void)
{
  return func_new(__func_real);
}

/**
 @if en
 @brief Symbolic expressions: real rmulti.
 @param[in] x Argument `rmulti *x`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_rmulti(x);
 @endcode
 @see func_new(), rset_r(), func_real_p()
 @else
 @brief 数式処理の多倍長実数・多倍長実数。
 @param[in] x 引数 x（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_rmulti(x);
 @endcode
 @see func_new(), rset_r(), func_real_p()
 @endif
 */
func_t *func_real_rmulti(rmulti *x)
{
  func_t *f=NULL;
  f=func_new(__func_real);
  rset_r(func_real_p(f),x);
  return func_real_eval(f);
}

/**
 @if en
 @brief Symbolic expressions: real str.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_str(str);
 @endcode
 @see func_new(), rset_s(), func_real_p()
 @else
 @brief 数式処理の多倍長実数・文字列。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_str(str);
 @endcode
 @see func_new(), rset_s(), func_real_p()
 @endif
 */
func_t *func_real_str(char *str)
{
  func_t *f=NULL;
  f=func_new(__func_real);
  rset_s(func_real_p(f),str);
  return func_real_eval(f);
}

////////////////////////////////////////////////

//////////////////////

/**
 @if en
 @brief Symbolic expressions: real get bigint.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_bigint_eval(g)`.
 @code{.c}
 func_t * result = func_real_get_bigint(f);
 @endcode
 @see func_is_real(), func_bigint(), rset_r(), func_real_p(), rset_i()
 @else
 @brief 数式処理の多倍長実数・取得・有理数。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_bigint_eval(g)`。
 @code{.c}
 func_t * result = func_real_get_bigint(f);
 @endcode
 @see func_is_real(), func_bigint(), rset_r(), func_real_p(), rset_i()
 @endif
 */
func_t *func_real_get_bigint(func_t *f)
{
  func_t *g=NULL;
  if(!func_is_real(f)){ FUNC_ERROR_ARG1("func_real_get_bigint",f); }
  g=func_bigint();
  rset_r(BIGINT_NUM(g->p.bi),func_real_p(f));
  rset_i(BIGINT_DEN(g->p.bi),1);
  return func_bigint_eval(g);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare real operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_bigint_cmp(f,g)`, `value`.
 @code{.c}
 int result = func_real_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_real_cast(), func_is_real(), cmp_rr()
 @else
 @brief 多倍長実数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_bigint_cmp(f,g)`, `value`。
 @code{.c}
 int result = func_real_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_in_real(), func_real_cast(), func_is_real(), cmp_rr()
 @endif
 */
int func_real_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if(func_in_bigint(f) && func_in_bigint(g)){ return func_bigint_cmp(f,g); }
  if(!func_in_real(f) || !func_in_real(g)){ FUNC_ERROR_ARG2("func_real_cmp",f,g); }
  a=func_real_cast(FR(f));
  b=func_real_cast(FR(g));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_cmp",f,g); }
  value=cmp_rr(func_real_p(a),func_real_p(b));
  a=func_del(a);
  b=func_del(b);
  return value;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (real add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_add(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), radd_rr()
 @else
 @brief `f1 + f2` を計算（多倍長実数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_add(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), radd_rr()
 @endif
 */
func_t *func_real_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_real(f1) || !func_in_real(f2)){ FUNC_ERROR_ARG2("func_real_add",f1,f2); }
  a=func_real_cast(FR(f1));
  b=func_real_cast(FR(f2));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_add",f1,f2); }
  f=func_real();
  radd_rr(func_real_p(f),func_real_p(a),func_real_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 - f2` (real sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_sub(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rsub_rr()
 @else
 @brief `f1 - f2` を計算（多倍長実数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_sub(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rsub_rr()
 @endif
 */
func_t *func_real_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_real(f1) || !func_in_real(f2)){ FUNC_ERROR_ARG2("func_real_sub",f1,f2); }
  a=func_real_cast(FR(f1));
  b=func_real_cast(FR(f2));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_sub",f1,f2); }
  f=func_real();
  rsub_rr(func_real_p(f),func_real_p(a),func_real_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 * f2` (real mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_mul(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rmul_rr()
 @else
 @brief `f1 * f2` を計算（多倍長実数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_mul(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rmul_rr()
 @endif
 */
func_t *func_real_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_real(f1) || !func_in_real(f2)){ FUNC_ERROR_ARG2("func_real_mul",f1,f2); }
  a=func_real_cast(FR(f1));
  b=func_real_cast(FR(f2));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_mul",f1,f2); }
  f=func_real();
  rmul_rr(func_real_p(f),func_real_p(a),func_real_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 / f2` (real div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_div(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rdiv_rr()
 @else
 @brief `f1 / f2` を計算（多倍長実数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_div(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rdiv_rr()
 @endif
 */
func_t *func_real_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_real(f1) || !func_in_real(f2)){ FUNC_ERROR_ARG2("func_real_div",f1,f2); }
  a=func_real_cast(FR(f1));
  b=func_real_cast(FR(f2));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_div",f1,f2); }
  f=func_real();
  rdiv_rr(func_real_p(f),func_real_p(a),func_real_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 ^ f2` (real pow).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_pow(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rpow_rr()
 @else
 @brief `f1 ^ f2` を計算（多倍長実数・べき）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_pow(f1, f2);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rpow_rr()
 @endif
 */
func_t *func_real_pow(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_real(f1) || !func_in_real(f2)){ FUNC_ERROR_ARG2("func_real_pow",f1,f2); }
  a=func_real_cast(FR(f1));
  b=func_real_cast(FR(f2));
  if(!func_is_real(a) || !func_is_real(b)){ FUNC_ERROR_ARG2("func_real_pow",f1,f2); }
  f=func_real();
  rpow_rr(func_real_p(f),func_real_p(a),func_real_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_real_eval(f);
}


/**
 @if en
 @brief Symbolic expressions: real inv.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_inv(f1);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rinv_r()
 @else
 @brief 数式処理の多倍長実数・逆数。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_inv(f1);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rinv_r()
 @endif
 */
func_t *func_real_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!func_in_real(f1)){ FUNC_ERROR_ARG1("func_real_inv",f1); }
  a=func_real_cast(FR(f1));
  if(!func_is_real(a)){ FUNC_ERROR_ARG1("func_real_inv",f1); }
  f=func_real();
  rinv_r(func_real_p(f),func_real_p(a));
  f1=func_del(f1);
  a=func_del(a);
  return func_real_eval(f);
}

/**
 @if en
 @brief Symbolic expressions: real pow n.
 @param[in] f1 Transfer one owned reference.
 @param[in] p Argument `int p`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_eval(f)`.
 @code{.c}
 func_t * result = func_real_pow_n(f1, p);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rpow_ri()
 @else
 @brief 数式処理の多倍長実数・べき・整数指数。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] p 引数 p（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_eval(f)`。
 @code{.c}
 func_t * result = func_real_pow_n(f1, p);
 @endcode
 @see func_in_real(), func_real_cast(), func_is_real(), func_real(), rpow_ri()
 @endif
 */
func_t *func_real_pow_n(func_t *f1, int p)
{
  func_t *f=NULL,*a=NULL;
  if(!func_in_real(f1)){ FUNC_ERROR_ARG1("func_real_pow_n",f1); }
  a=func_real_cast(FR(f1));
  if(!func_is_real(a)){ FUNC_ERROR_ARG1("func_real_pow_n",f1); }
  f=func_real();
  rpow_ri(func_real_p(f),func_real_p(a),p);
  f1=func_del(f1);
  a=func_del(a);
  return func_real_eval(f);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: real cast.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_real_cast(g);
 @endcode
 @see func_is(), func_real(), rset_nan(), func_real_p(), rset_inf()
 @else
 @brief 数式処理の多倍長実数・型変換。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_real_cast(g);
 @endcode
 @see func_is(), func_real(), rset_nan(), func_real_p(), rset_inf()
 @endif
 */
func_t *func_real_cast(func_t *g)
{
  func_t *f=NULL;
  if     (func_is(g,"nan")) { f=func_real(); rset_nan(func_real_p(f)); }
  else if(func_is(g,"inf")) { f=func_real(); rset_inf(func_real_p(f),1); }
  else if(func_is_zero(g))  { f=func_real(); rset_zero(func_real_p(f)); }
  else if(func_is_one(g))   { f=func_real(); rset_one(func_real_p(f)); }
  else if(func_is_bigint(g)){ f=func_real(); bigint_get_rmulti(func_real_p(f),func_bigint_p(g)); }
  else if(func_is_real(g))  { f=FR(g); }
  g=func_del(g);
  return f;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for real.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_real)`.
 @code{.c}
 int result = func_is_real(f);
 @endcode
 @see func_real.c
 @else
 @brief 多倍長実数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_real)`。
 @code{.c}
 int result = func_is_real(f);
 @endcode
 @see func_real.c
 @endif
 */
int func_is_real(func_t *f)
{
  return func_is(f,__func_real);
}

/**
 @if en
 @brief Symbolic expressions: in real.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(f!=NULL&&(func_is_real(f)||func_in_bigint(f)))`.
 @code{.c}
 int result = func_in_real(f);
 @endcode
 @see func_is_real(), func_in_bigint()
 @else
 @brief 数式処理の型変換可否・多倍長実数。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(f!=NULL&&(func_is_real(f)||func_in_bigint(f)))`。
 @code{.c}
 int result = func_in_real(f);
 @endcode
 @see func_is_real(), func_in_bigint()
 @endif
 */
int func_in_real(func_t *f)
{
  return (f!=NULL && (func_is_real(f) || func_in_bigint(f)));
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for real.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_REAL`, `type = FUNC_SCALAR`, `ptype = FUNC_P_REAL`, `eval = func_real_eval`, `print = func_real_print`. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_real_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief real の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_REAL`, `type = FUNC_SCALAR`, `ptype = FUNC_P_REAL`, `eval = func_real_eval`, `print = func_real_print`。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_real_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_real_new(void)
{
  func_t *f=func_builtin_new(__func_real);
  func_builtin_p(f)->order=FUNC_ORDER_REAL;
  func_builtin_p(f)->type=FUNC_SCALAR;
  func_builtin_p(f)->ptype=FUNC_P_REAL;
  func_builtin_p(f)->p_new=func_real_p_new;
  func_builtin_p(f)->p_del=func_real_p_del;
  func_builtin_p(f)->p_clone=func_real_p_clone;
  func_builtin_p(f)->p_cmp=func_real_cmp;
  func_builtin_p(f)->eval=func_real_eval;
  func_builtin_p(f)->print=func_real_print;
  return f;
}

//EOF
