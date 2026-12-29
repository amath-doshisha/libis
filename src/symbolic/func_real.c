/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) libis_func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

/**
 @if en
 @brief Parse real syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_real_str()
 @else
 @brief 多倍長実数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_real_str()
 @endif
 */
func_t *libis_func_real_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if     (libis_str_match(libis_func_strings_at(f,0),"^%p?%d+.%d*$",NULL,NULL))        { g=libis_func_real_str(libis_func_strings_at(f,0)); }
    else if(libis_str_match(libis_func_strings_at(f,0),"^%p?%d*.%d+$",NULL,NULL))        { g=libis_func_real_str(libis_func_strings_at(f,0)); }
    else if(libis_str_match(libis_func_strings_at(f,0),"^%p?%d+.?%d*e%p?%d+$",NULL,NULL)){ g=libis_func_real_str(libis_func_strings_at(f,0)); }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  return g;
}

////////////////////////////////////////////////

/**
 @if en
 @brief Print the real value in parentheses with up to five significant digits.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_real_print(f);
 @endcode
 @see libis_rget_sgn(), libis_func_real_p(), mpfr_printf()
 @else
 @brief 実数値を有効数字 5 桁まで丸括弧で囲んで表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_real_print(f);
 @endcode
 @see libis_rget_sgn(), libis_func_real_p(), mpfr_printf()
 @endif
 */
void libis_func_real_print(func_t *f)
{
  if(libis_rget_sgn(libis_func_real_p(f))<0){
    mpfr_printf("(%.5Rg)",libis_func_real_p(f));
  }else{
    mpfr_printf("(%.5Rg)",libis_func_real_p(f));
  }
}

////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the real number payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_real_p_new(f);
 @endcode
 @see libis_func_real_p_del(), libis_rallocate()
 @else
 @brief f の実数データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_real_p_new(f);
 @endcode
 @see libis_func_real_p_del(), libis_rallocate()
 @endif
 */
void libis_func_real_p_new(func_t *f)
{
  if(f->p.rm!=NULL){ libis_func_real_p_del(f); }
  f->ptype=FUNC_P_REAL;
  f->p.rm=libis_rallocate();
}

/**
 @if en
 @brief Release the real number payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_real_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rmfree()
 @else
 @brief f の実数データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_real_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rmfree()
 @endif
 */
void libis_func_real_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_REAL){ FUNC_ERROR_ARG1("libis_func_real_p_del",f); }
  if(f->p.rm!=NULL){
    f->ptype=FUNC_P_NULL;
    f->p.rm=libis_rmfree(f->p.rm);
  }
}

/**
 @if en
 @brief Copy the real number payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_real_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_real_p_del(), libis_rallocate_clone()
 @else
 @brief g の実数データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_real_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_real_p_del(), libis_rallocate_clone()
 @endif
 */
void libis_func_real_p_clone(func_t *f, func_t *g)
{
  if(f==g) return;
  if(libis_func_ptype(g)!=FUNC_P_REAL){ FUNC_ERROR_ARG2("libis_func_real_p_clone",f,g); }
  if(f->p.rm!=NULL){ libis_func_real_p_del(f); }
  f->ptype=FUNC_P_REAL;
  f->p.rm=libis_rallocate_clone(g->p.rm);
}

/**
 @if en
 @brief Access the real payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 rmulti * result = libis_func_real_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 多倍長実数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 rmulti * result = libis_func_real_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
rmulti *libis_func_real_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_REAL){ FUNC_ERROR_ARG1("libis_func_real_p",f); }
  return f->p.rm;
}

//////////////////////////////////////////////////

/**
 @if en
 @brief Simplify real nodes representing NaN, either infinity, zero or one to their symbolic constants. Both infinities give inf.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_eval(f);
 @endcode
 @see libis_func_is_real(), libis_ris_nan(), libis_func_real_p(), libis_func_del(), libis_ris_inf()
 @else
 @brief NaN、正負の無限大、0、1 を対応する定数ノードに簡約する。無限大は符号によらず inf となる。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_eval(f);
 @endcode
 @see libis_func_is_real(), libis_ris_nan(), libis_func_real_p(), libis_func_del(), libis_ris_inf()
 @endif
 */
func_t *libis_func_real_eval(func_t *f)
{
  if     (!libis_func_is_real(f))           { FUNC_ERROR_ARG1("libis_func_real_eval",f); }
  else if(libis_ris_nan(libis_func_real_p(f)))    { f=libis_func_del(f); return libis_func_nan(); }
  else if(libis_ris_inf(libis_func_real_p(f)))    { f=libis_func_del(f); return libis_func_inf(); }
  else if(!libis_ris_number(libis_func_real_p(f))){ f=libis_func_del(f); return libis_func_nan(); }
  else if(libis_ris_zero(libis_func_real_p(f)))   { f=libis_func_del(f); return libis_func_zero(); }
  else if(libis_eq_rd(libis_func_real_p(f),1))    { f=libis_func_del(f); return libis_func_one(); }
  return f;
}


//////////////////////////////////////////////////

static char *__func_real="@R";

/**
 @if en
 @brief Create an expression holding a real number.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_real();
 @endcode
 @see func_real.c
 @else
 @brief 実数を格納する式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_real();
 @endcode
 @see func_real.c
 @endif
 */
func_t *libis_func_real(void)
{
  return libis_func_new(__func_real);
}

/**
 @if en
 @brief Copy x into a real expression.
 @param[in] x Input value copied at the destination precision. Ownership stays with the caller.
 @return Simplified real expression, possibly a symbolic constant. Release with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_rmulti(x);
 @endcode
 @see libis_func_new(), libis_rset_r(), libis_func_real_p()
 @else
 @brief x の値を実数の式に複製する。
 @param[in] x 格納先の精度で複製する入力値。所有権は呼出側に残る。
 @return 簡約後の実数式。定数ノードになる場合がある。結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_rmulti(x);
 @endcode
 @see libis_func_new(), libis_rset_r(), libis_func_real_p()
 @endif
 */
func_t *libis_func_real_rmulti(rmulti *x)
{
  func_t *f=NULL;
  f=libis_func_new(__func_real);
  libis_rset_r(libis_func_real_p(f),x);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Convert a numeric string to a real expression.
 @param[in] str NUL-terminated text.
 @return Simplified real expression, possibly a symbolic constant. Release with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_str(str);
 @endcode
 @see libis_func_new(), libis_rset_s(), libis_func_real_p()
 @else
 @brief 数値文字列を実数の式に変換する。
 @param[in] str NUL 終端文字列。
 @return 簡約後の実数式。定数ノードになる場合がある。結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_str(str);
 @endcode
 @see libis_func_new(), libis_rset_s(), libis_func_real_p()
 @endif
 */
func_t *libis_func_real_str(char *str)
{
  func_t *f=NULL;
  f=libis_func_new(__func_real);
  libis_rset_s(libis_func_real_p(f),str);
  return libis_func_real_eval(f);
}

////////////////////////////////////////////////

//////////////////////

/**
 @if en
 @brief Return the exact reduced fraction of the stored binary value.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_get_bigint(f);
 @endcode
 @see libis_rclone_r(), libis_bigint_normalize()
 @else
 @brief 格納済みの二進浮動小数点数を正確な既約分数に変換する。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_get_bigint(f);
 @endcode
 @see libis_rclone_r(), libis_bigint_normalize()
 @endif
 */
func_t *libis_func_real_get_bigint(func_t *f)
{
  func_t *g=NULL;
  if(!libis_func_is_real(f)){ FUNC_ERROR_ARG1("libis_func_real_get_bigint",f); }
  g=libis_func_bigint();
  libis_rclone_r(BIGINT_NUM(g->p.bi),libis_func_real_p(f));
  libis_rset_i(BIGINT_DEN(g->p.bi),1);
  libis_bigint_normalize(g->p.bi);
  return libis_func_bigint_eval(g);
}

///////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare real operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Signed comparison, using rational arithmetic when both values are rational.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 int result = libis_func_real_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_cmp_rr()
 @else
 @brief 多倍長実数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 両方が有理数なら有理数として比較し、比較の結果を負、0、正の値で返す。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 int result = libis_func_real_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_cmp_rr()
 @endif
 */
int libis_func_real_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if(libis_func_in_bigint(f) && libis_func_in_bigint(g)){ return libis_func_bigint_cmp(f,g); }
  if(!libis_func_in_real(f) || !libis_func_in_real(g)){ FUNC_ERROR_ARG2("libis_func_real_cmp",f,g); }
  a=libis_func_real_cast(FR(f));
  b=libis_func_real_cast(FR(g));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_cmp",f,g); }
  value=libis_cmp_rr(libis_func_real_p(a),libis_func_real_p(b));
  a=libis_func_del(a);
  b=libis_func_del(b);
  return value;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (real add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_add(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_radd_rr()
 @else
 @brief `f1 + f2` を計算（多倍長実数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_add(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_radd_rr()
 @endif
 */
func_t *libis_func_real_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_real(f1) || !libis_func_in_real(f2)){ FUNC_ERROR_ARG2("libis_func_real_add",f1,f2); }
  a=libis_func_real_cast(FR(f1));
  b=libis_func_real_cast(FR(f2));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_add",f1,f2); }
  f=libis_func_real();
  libis_radd_rr(libis_func_real_p(f),libis_func_real_p(a),libis_func_real_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 - f2` (real sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_sub(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rsub_rr()
 @else
 @brief `f1 - f2` を計算（多倍長実数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_sub(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rsub_rr()
 @endif
 */
func_t *libis_func_real_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_real(f1) || !libis_func_in_real(f2)){ FUNC_ERROR_ARG2("libis_func_real_sub",f1,f2); }
  a=libis_func_real_cast(FR(f1));
  b=libis_func_real_cast(FR(f2));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_sub",f1,f2); }
  f=libis_func_real();
  libis_rsub_rr(libis_func_real_p(f),libis_func_real_p(a),libis_func_real_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 * f2` (real mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_mul(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rmul_rr()
 @else
 @brief `f1 * f2` を計算（多倍長実数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_mul(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rmul_rr()
 @endif
 */
func_t *libis_func_real_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_real(f1) || !libis_func_in_real(f2)){ FUNC_ERROR_ARG2("libis_func_real_mul",f1,f2); }
  a=libis_func_real_cast(FR(f1));
  b=libis_func_real_cast(FR(f2));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_mul",f1,f2); }
  f=libis_func_real();
  libis_rmul_rr(libis_func_real_p(f),libis_func_real_p(a),libis_func_real_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 / f2` (real div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_div(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rdiv_rr()
 @else
 @brief `f1 / f2` を計算（多倍長実数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_div(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rdiv_rr()
 @endif
 */
func_t *libis_func_real_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_real(f1) || !libis_func_in_real(f2)){ FUNC_ERROR_ARG2("libis_func_real_div",f1,f2); }
  a=libis_func_real_cast(FR(f1));
  b=libis_func_real_cast(FR(f2));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_div",f1,f2); }
  f=libis_func_real();
  libis_rdiv_rr(libis_func_real_p(f),libis_func_real_p(a),libis_func_real_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Evaluate `f1 ^ f2` (real pow).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_pow(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rpow_rr()
 @else
 @brief `f1 ^ f2` を計算（多倍長実数・べき）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_pow(f1, f2);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rpow_rr()
 @endif
 */
func_t *libis_func_real_pow(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_real(f1) || !libis_func_in_real(f2)){ FUNC_ERROR_ARG2("libis_func_real_pow",f1,f2); }
  a=libis_func_real_cast(FR(f1));
  b=libis_func_real_cast(FR(f2));
  if(!libis_func_is_real(a) || !libis_func_is_real(b)){ FUNC_ERROR_ARG2("libis_func_real_pow",f1,f2); }
  f=libis_func_real();
  libis_rpow_rr(libis_func_real_p(f),libis_func_real_p(a),libis_func_real_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_real_eval(f);
}


/**
 @if en
 @brief Compute the reciprocal of the real number.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_inv(f1);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rinv_r()
 @else
 @brief 実数の逆数を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_inv(f1);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rinv_r()
 @endif
 */
func_t *libis_func_real_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!libis_func_in_real(f1)){ FUNC_ERROR_ARG1("libis_func_real_inv",f1); }
  a=libis_func_real_cast(FR(f1));
  if(!libis_func_is_real(a)){ FUNC_ERROR_ARG1("libis_func_real_inv",f1); }
  f=libis_func_real();
  libis_rinv_r(libis_func_real_p(f),libis_func_real_p(a));
  f1=libis_func_del(f1);
  a=libis_func_del(a);
  return libis_func_real_eval(f);
}

/**
 @if en
 @brief Raise the real number to an integer power.
 @param[in] f1 Transfer one owned reference.
 @param[in] p Signed integer exponent.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_pow_n(f1, p);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rpow_ri()
 @else
 @brief 実数の整数乗を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] p 整数の指数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_pow_n(f1, p);
 @endcode
 @see libis_func_in_real(), libis_func_real_cast(), libis_func_is_real(), libis_func_real(), libis_rpow_ri()
 @endif
 */
func_t *libis_func_real_pow_n(func_t *f1, int p)
{
  func_t *f=NULL,*a=NULL;
  if(!libis_func_in_real(f1)){ FUNC_ERROR_ARG1("libis_func_real_pow_n",f1); }
  a=libis_func_real_cast(FR(f1));
  if(!libis_func_is_real(a)){ FUNC_ERROR_ARG1("libis_func_real_pow_n",f1); }
  f=libis_func_real();
  libis_rpow_ri(libis_func_real_p(f),libis_func_real_p(a),p);
  f1=libis_func_del(f1);
  a=libis_func_del(a);
  return libis_func_real_eval(f);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Convert the expression to a real number node.
 @param[in] g Transfer one owned reference.
 @return A real node for inputs accepted by libis_func_in_real(), nan or inf. Otherwise NULL. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_real_cast(g);
 @endcode
 @see libis_func_is(), libis_func_real(), libis_rset_nan(), libis_func_real_p(), libis_rset_inf()
 @else
 @brief 式を実数ノードに変換する。
 @param[in] g 所有する参照を一つ渡す。
 @return libis_func_in_real() が認める入力と nan、inf には実数ノードを返す。その他は NULL。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_real_cast(g);
 @endcode
 @see libis_func_is(), libis_func_real(), libis_rset_nan(), libis_func_real_p(), libis_rset_inf()
 @endif
 */
func_t *libis_func_real_cast(func_t *g)
{
  func_t *f=NULL;
  if     (libis_func_is(g,"nan")) { f=libis_func_real(); libis_rset_nan(libis_func_real_p(f)); }
  else if(libis_func_is(g,"inf")) { f=libis_func_real(); libis_rset_inf(libis_func_real_p(f),1); }
  else if(libis_func_is_zero(g))  { f=libis_func_real(); libis_rset_zero(libis_func_real_p(f)); }
  else if(libis_func_is_one(g))   { f=libis_func_real(); libis_rset_one(libis_func_real_p(f)); }
  else if(libis_func_is_bigint(g)){ f=libis_func_real(); libis_bigint_get_rmulti(libis_func_real_p(f),libis_func_bigint_p(g)); }
  else if(libis_func_is_real(g))  { f=FR(g); }
  g=libis_func_del(g);
  return f;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for real.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_real(f);
 @endcode
 @see func_real.c
 @else
 @brief 多倍長実数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_real(f);
 @endcode
 @see func_real.c
 @endif
 */
int libis_func_is_real(func_t *f)
{
  return libis_func_is(f,__func_real);
}

/**
 @if en
 @brief Test for a real node or a value accepted by libis_func_in_bigint().
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_in_real(f);
 @endcode
 @see libis_func_is_real(), libis_func_in_bigint()
 @else
 @brief 実数ノードまたは libis_func_in_bigint() が受け付ける値かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_in_real(f);
 @endcode
 @see libis_func_is_real(), libis_func_in_bigint()
 @endif
 */
int libis_func_in_real(func_t *f)
{
  return (f!=NULL && (libis_func_is_real(f) || libis_func_in_bigint(f)));
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for real.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_REAL`, `type = FUNC_SCALAR`, `ptype = FUNC_P_REAL`, `eval = libis_func_real_eval`, `print = libis_func_real_print`. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_op_real_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief real の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_REAL`, `type = FUNC_SCALAR`, `ptype = FUNC_P_REAL`, `eval = libis_func_real_eval`, `print = libis_func_real_print`。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_op_real_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_real_new(void)
{
  func_t *f=libis_func_builtin_new(__func_real);
  libis_func_builtin_p(f)->order=FUNC_ORDER_REAL;
  libis_func_builtin_p(f)->type=FUNC_SCALAR;
  libis_func_builtin_p(f)->ptype=FUNC_P_REAL;
  libis_func_builtin_p(f)->p_new=libis_func_real_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_real_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_real_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_real_cmp;
  libis_func_builtin_p(f)->eval=libis_func_real_eval;
  libis_func_builtin_p(f)->print=libis_func_real_print;
  return f;
}

//EOF
