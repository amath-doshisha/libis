/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_bigint.h"

#define FR(F) libis_func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

/**
 @if en
 @brief Parse bigint syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_bigint_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_bigint_str()
 @else
 @brief 有理数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_bigint_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_bigint_str()
 @endif
 */
func_t *libis_func_bigint_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^-?%d+$",NULL,NULL)){ // Z
      g=libis_func_bigint_str(libis_func_strings_at(f,0),"1");
    }else if(libis_str_match(libis_func_strings_at(f,0),"^(-?%d+)$",NULL,NULL)){ // Z
      a=libis_strings_split(libis_func_strings_at(f,0),"()",NULL,NULL,SPC);
      if(libis_strings_size(a)==1){ g=libis_func_bigint_str(libis_strings_at(a,0),"1"); }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^-?%d+/%d+$",NULL,NULL)){ // Q
      a=libis_strings_split(libis_func_strings_at(f,0),"/",NULL,NULL,SPC);
      if(libis_strings_size(a)==2){ g=libis_func_bigint_str(libis_strings_at(a,0),libis_strings_at(a,1)); }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^(-?%d+/%d+)$",NULL,NULL)){ // Q
      a=libis_strings_split(libis_func_strings_at(f,0),"/()",NULL,NULL,SPC);
      if(a->n==2){ g=libis_func_bigint_str(libis_strings_at(a,0),libis_strings_at(a,1)); }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Print the bigint representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_bigint_print(f);
 @endcode
 @see libis_bigint_print(), libis_func_bigint_p()
 @else
 @brief 有理数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_bigint_print(f);
 @endcode
 @see libis_bigint_print(), libis_func_bigint_p()
 @endif
 */
void libis_func_bigint_print(func_t *f)
{
  libis_bigint_print(libis_func_bigint_p(f));
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the rational number payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_bigint_p_new(f);
 @endcode
 @see libis_func_bigint_p_del(), libis_bigint_allocate()
 @else
 @brief f の有理数データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_bigint_p_new(f);
 @endcode
 @see libis_func_bigint_p_del(), libis_bigint_allocate()
 @endif
 */
void libis_func_bigint_p_new(func_t *f)
{
  if(f->p.bi!=NULL){ libis_func_bigint_p_del(f); }
  f->ptype=FUNC_P_BIGINT;
  f->p.bi=libis_bigint_allocate();
}

/**
 @if en
 @brief Release the rational number payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_bigint_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_bigint_free()
 @else
 @brief f の有理数データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_bigint_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_bigint_free()
 @endif
 */
void libis_func_bigint_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG1("libis_func_bigint_p_del",f); }
  if(f->p.bi!=NULL){
    f->p.bi=libis_bigint_free(f->p.bi);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the rational number payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_bigint_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_bigint_p_del(), libis_bigint_allocate_clone()
 @else
 @brief g の有理数データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_bigint_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_bigint_p_del(), libis_bigint_allocate_clone()
 @endif
 */
void libis_func_bigint_p_clone(func_t *f, func_t *g)
{
  if(f==g) return;
  if(libis_func_ptype(g)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG2("libis_func_bigint_p_clone",f,g); }
  if(f->p.bi!=NULL){ libis_func_bigint_p_del(f); }
  f->ptype=FUNC_P_BIGINT;
  f->p.bi=libis_bigint_allocate_clone(g->p.bi);
}

/**
 @if en
 @brief Access the bigint payload.
 @param[in] f Expression node f.
 @return Borrowed bigint *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 bigint * result = libis_func_bigint_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 有理数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する bigint *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 bigint * result = libis_func_bigint_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
bigint *libis_func_bigint_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG1("libis_func_bigint_p",f); }
  return f->p.bi;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Replace NaN, infinity, zero and one by their constant nodes. Return other rational nodes unchanged.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_eval(f);
 @endcode
 @see libis_func_is_bigint(), libis_bigint_is_nan(), libis_func_del(), libis_bigint_is_inf(), libis_bigint_is_zero()
 @else
 @brief NaN、無限大、0、1 を対応する定数ノードに置き換える。その他の有理数ノードはそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_eval(f);
 @endcode
 @see libis_func_is_bigint(), libis_bigint_is_nan(), libis_func_del(), libis_bigint_is_inf(), libis_bigint_is_zero()
 @endif
 */
func_t *libis_func_bigint_eval(func_t *f)
{
  if     (!libis_func_is_bigint(f))      { FUNC_ERROR_ARG1("libis_func_bigint_eval",f); }
  else if(libis_bigint_is_nan(f->p.bi))  { f=libis_func_del(f); return libis_func_nan(); }
  else if(libis_bigint_is_inf(f->p.bi))  { f=libis_func_del(f); return libis_func_inf(); }
  else if(libis_bigint_is_zero(f->p.bi)) { f=libis_func_del(f); return libis_func_zero(); }
  else if(libis_bigint_is_one(f->p.bi))  { f=libis_func_del(f); return libis_func_one(); }
  else                             { return f; }
}

/////////////////////////////////////////////////////

static char *__func_bigint="@Q";

/**
 @if en
 @brief Create an expression holding a rational number.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_bigint();
 @endcode
 @see func_bigint.c
 @else
 @brief 有理数を格納する式を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_bigint();
 @endcode
 @see func_bigint.c
 @endif
 */
func_t *libis_func_bigint(void)
{
  return libis_func_new(__func_bigint);
}

/**
 @if en
 @brief Construct and simplify the rational number num/den from integer arguments.
 @param[in] num Numerator.
 @param[in] den Denominator.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_bigint_int(num, den);
 @endcode
 @see libis_func_new(), libis_bigint_set_int()
 @else
 @brief 整数の分子 num と分母 den から有理数を作り簡約する。
 @param[in] num 分子。
 @param[in] den 分母。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_bigint_int(num, den);
 @endcode
 @see libis_func_new(), libis_bigint_set_int()
 @endif
 */
func_t *libis_func_bigint_int(int num, int den)
{
  func_t *f=NULL;
  f=libis_func_new(__func_bigint);
  libis_bigint_set_int(f->p.bi,num,den);
  return libis_func_bigint_eval(f);
}

/**
 @if en
 @brief Construct and simplify a rational number from numerator and denominator strings.
 @param[in] num Numerator as a NUL-terminated string.
 @param[in] den Denominator as a NUL-terminated string.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_bigint_str(num, den);
 @endcode
 @see libis_func_new(), libis_bigint_set_str()
 @else
 @brief 分子と分母の文字列から有理数を作り簡約する。
 @param[in] num 分子の NUL 終端文字列。
 @param[in] den 分母の NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_bigint_str(num, den);
 @endcode
 @see libis_func_new(), libis_bigint_set_str()
 @endif
 */
func_t *libis_func_bigint_str(char *num, char *den)
{
  func_t *f=NULL;
  f=libis_func_new(__func_bigint);
  libis_bigint_set_str(f->p.bi,num,den);
  return libis_func_bigint_eval(f);
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Test whether the rational node represents an integer.
 @param[in] f Expression node f.
 @return 1 for an integral bigint node, 0 otherwise, including the separate zero and one nodes.
 @code{.c}
 int result = libis_func_bigint_is_integer(f);
 @endcode
 @see libis_func_is_bigint(), libis_bigint_is_integer()
 @else
 @brief 有理数ノードの値が整数かを判定する。
 @param[in] f 式ノード f。
 @return 整数値の bigint ノードなら 1、それ以外は 0。独立した定数ノードの 0 と 1 は対象外。
 @code{.c}
 int result = libis_func_bigint_is_integer(f);
 @endcode
 @see libis_func_is_bigint(), libis_bigint_is_integer()
 @endif
 */
int libis_func_bigint_is_integer(func_t *f)
{
  return (libis_func_is_bigint(f) && libis_bigint_is_integer(f->p.bi));
}

/**
 @if en
 @brief Return the sign of the rational value.
 @param[in] f Non-null bigint node with a normalized rational value.
 @return Sign of the numerator.
 @code{.c}
 int result = libis_func_bigint_sgn(f);
 @endcode
 @see func_bigint.c
 @else
 @brief 有理数の符号を返す。
 @param[in] f 正規化された有理数を格納する非 NULL の bigint ノード。
 @return 分子の符号。
 @code{.c}
 int result = libis_func_bigint_sgn(f);
 @endcode
 @see func_bigint.c
 @endif
 */
int libis_func_bigint_sgn(func_t *f)
{
  return libis_bigint_sgn(f->p.bi);
}

/**
 @if en
 @brief Extract a signed integer from an integral rational node.
 @param[in] f Expression node f.
 @return Integer value clamped to the range of int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_bigint_get_si(f);
 @endcode
 @see libis_func_bigint_is_integer()
 @else
 @brief 整数値を持つ有理数ノードから符号付き整数を取り出す。
 @param[in] f 式ノード f。
 @return int の範囲に収めた整数値。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_bigint_get_si(f);
 @endcode
 @see libis_func_bigint_is_integer()
 @endif
 */
int libis_func_bigint_get_si(func_t *f)
{
  if(!libis_func_bigint_is_integer(f)){ FUNC_ERROR_ARG1("libis_func_bigint_get_si",f); }
  return libis_bigint_get_si(f->p.bi);
}

////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for bigint.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_bigint(f);
 @endcode
 @see func_bigint.c
 @else
 @brief 有理数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_bigint(f);
 @endcode
 @see func_bigint.c
 @endif
 */
int libis_func_is_bigint(func_t *f)
{
  return libis_func_is(f,__func_bigint);
}

/**
 @if en
 @brief Test for a rational node or the constants zero and one.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_in_bigint(f);
 @endcode
 @see libis_func_is_zero(), libis_func_is_one(), libis_func_is_bigint()
 @else
 @brief 有理数ノードまたは定数の 0、1 かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_in_bigint(f);
 @endcode
 @see libis_func_is_zero(), libis_func_is_one(), libis_func_is_bigint()
 @endif
 */
int libis_func_in_bigint(func_t *f)
{
  return (libis_func_is_zero(f) || libis_func_is_one(f) || libis_func_is_bigint(f));
}

/**
 @if en
 @brief Convert the expression to a rational number node.
 @param[in] f Transfer one owned reference.
 @return Rational node for zero, one or a bigint input. Other inputs give NULL. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_bigint_cast(f);
 @endcode
 @see libis_func_is_zero(), libis_func_bigint(), libis_bigint_set_zero(), libis_func_is_one(), libis_bigint_set_one()
 @else
 @brief 式を有理数ノードに変換する。
 @param[in] f 所有する参照を一つ渡す。
 @return 0、1、bigint には有理数ノードを返す。それ以外は NULL。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_bigint_cast(f);
 @endcode
 @see libis_func_is_zero(), libis_func_bigint(), libis_bigint_set_zero(), libis_func_is_one(), libis_bigint_set_one()
 @endif
 */
func_t *libis_func_bigint_cast(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_zero(f))  { g=libis_func_bigint(); libis_bigint_set_zero(g->p.bi); }
  else if(libis_func_is_one(f))   { g=libis_func_bigint(); libis_bigint_set_one(g->p.bi); }
  else if(libis_func_is_bigint(f)){ g=FR(f); }
  f=libis_func_del(f);
  return g;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare bigint operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Signed comparison of the cross products of normalized rationals.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_bigint_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_bigint_cmp(), libis_func_bigint_p()
 @else
 @brief 有理数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 正規化された有理数の分子と相手の分母の積どうしを比較した負、0、正の値。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_bigint_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_bigint_cmp(), libis_func_bigint_p()
 @endif
 */
int libis_func_bigint_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if(!libis_func_in_bigint(f) || !libis_func_in_bigint(g)){ FUNC_ERROR_ARG2("libis_func_bigint_cmp",f,g); }
  a=libis_func_bigint_cast(FR(f));
  b=libis_func_bigint_cast(FR(g));
  if(!libis_func_is_bigint(a) || !libis_func_is_bigint(b)){ FUNC_ERROR_ARG2("libis_func_bigint_cmp",f,g); }
  value=libis_bigint_cmp(libis_func_bigint_p(a),libis_func_bigint_p(b));
  a=libis_func_del(a);
  b=libis_func_del(b);
  return value;
}

////////////////////////////////////////////////////////

// f=f1+f2
/**
 @if en
 @brief Evaluate `f1 + f2` (bigint add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_add(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_add()
 @else
 @brief `f1 + f2` を計算（有理数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_add(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_add()
 @endif
 */
func_t *libis_func_bigint_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_bigint(f1) || !libis_func_in_bigint(f2)){ FUNC_ERROR_ARG2("libis_func_bigint_add",f1,f2); }
  a=libis_func_bigint_cast(FR(f1));
  b=libis_func_bigint_cast(FR(f2));
  if(!libis_func_is_bigint(a) || !libis_func_is_bigint(b)){ FUNC_ERROR_ARG2("libis_func_bigint_add",f1,f2); }
  f=libis_func_bigint();
  libis_bigint_add(libis_func_bigint_p(f),libis_func_bigint_p(a),libis_func_bigint_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_bigint_eval(f);
}

// f=f1-f2
/**
 @if en
 @brief Evaluate `f1 - f2` (bigint sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_sub(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_sub()
 @else
 @brief `f1 - f2` を計算（有理数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_sub(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_sub()
 @endif
 */
func_t *libis_func_bigint_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_bigint(f1) || !libis_func_in_bigint(f2)){ FUNC_ERROR_ARG2("libis_func_bigint_sub",f1,f2); }
  a=libis_func_bigint_cast(FR(f1));
  b=libis_func_bigint_cast(FR(f2));
  if(!libis_func_is_bigint(a) || !libis_func_is_bigint(b)){ FUNC_ERROR_ARG2("libis_func_bigint_sub",f1,f2); }
  f=libis_func_bigint();
  libis_bigint_sub(libis_func_bigint_p(f),libis_func_bigint_p(a),libis_func_bigint_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_bigint_eval(f);
}

// f=f1*f2
/**
 @if en
 @brief Evaluate `f1 * f2` (bigint mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_mul(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_mul()
 @else
 @brief `f1 * f2` を計算（有理数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_mul(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_mul()
 @endif
 */
func_t *libis_func_bigint_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_bigint(f1) || !libis_func_in_bigint(f2)){ FUNC_ERROR_ARG2("libis_func_bigint_mul",f1,f2); }
  a=libis_func_bigint_cast(FR(f1));
  b=libis_func_bigint_cast(FR(f2));
  if(!libis_func_is_bigint(a) || !libis_func_is_bigint(b)){ FUNC_ERROR_ARG2("libis_func_bigint_mul",f1,f2); }
  f=libis_func_bigint();
  libis_bigint_mul(libis_func_bigint_p(f),libis_func_bigint_p(a),libis_func_bigint_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_bigint_eval(f);
}

// f=f1/f2
/**
 @if en
 @brief Evaluate `f1 / f2` (bigint div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_div(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_div()
 @else
 @brief `f1 / f2` を計算（有理数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_div(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_div()
 @endif
 */
func_t *libis_func_bigint_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!libis_func_in_bigint(f1) || !libis_func_in_bigint(f2)){ FUNC_ERROR_ARG2("libis_func_bigint_div",f1,f2); }
  a=libis_func_bigint_cast(FR(f1));
  b=libis_func_bigint_cast(FR(f2));
  if(!libis_func_is_bigint(a) || !libis_func_is_bigint(b)){ FUNC_ERROR_ARG2("libis_func_bigint_div",f1,f2); }
  f=libis_func_bigint();
  libis_bigint_div(libis_func_bigint_p(f),libis_func_bigint_p(a),libis_func_bigint_p(b));
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return libis_func_bigint_eval(f);
}

// f=1/f1
/**
 @if en
 @brief Compute the reciprocal of the rational number.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_inv(f1);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_inv()
 @else
 @brief 有理数の逆数を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_inv(f1);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_cast(), libis_func_is_bigint(), libis_func_bigint(), libis_bigint_inv()
 @endif
 */
func_t *libis_func_bigint_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!libis_func_in_bigint(f1)){ FUNC_ERROR_ARG1("libis_func_bigint_inv",f1); }
  a=libis_func_bigint_cast(FR(f1));
  if(!libis_func_is_bigint(a)){ FUNC_ERROR_ARG1("libis_func_bigint_inv",f1); }
  f=libis_func_bigint();
  libis_bigint_inv(libis_func_bigint_p(f),libis_func_bigint_p(a));
  f1=libis_func_del(f1);
  a=libis_func_del(a);
  return libis_func_bigint_eval(f);
}

// g=f^p
/**
 @if en
 @brief Raise the rational number to an integer power.
 @param[in] f Transfer one owned reference.
 @param[in] p Integer exponent. Zero gives one, even for a zero base.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_bigint_pow_n(f, p);
 @endcode
 @see libis_func_in_bigint(), libis_func_del(), libis_func_bigint_cast(), libis_func_bigint(), libis_bigint_pow_n()
 @else
 @brief 有理数の整数乗を求める。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] p 整数の指数。指数が 0 なら底が 0 でも 1 を返す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_bigint_pow_n(f, p);
 @endcode
 @see libis_func_in_bigint(), libis_func_del(), libis_func_bigint_cast(), libis_func_bigint(), libis_bigint_pow_n()
 @endif
 */
func_t *libis_func_bigint_pow_n(func_t *f, int p)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_in_bigint(f)){ FUNC_ERROR_ARG1("libis_func_bigint_pow_n",f); }
  if(p==0){ f=libis_func_del(f); return libis_func_one(); }
  if(p==1){ return f; }
  a=libis_func_bigint_cast(FR(f));
  g=libis_func_bigint();
  libis_bigint_pow_n(libis_func_bigint_p(g),libis_func_bigint_p(a),p);
  f=libis_func_del(f);
  a=libis_func_del(a);
  return libis_func_bigint_eval(g);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for bigint.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_BIGINT`, `type = FUNC_SCALAR`, `ptype = FUNC_P_BIGINT`, `eval = libis_func_bigint_eval`, `print = libis_func_bigint_print`.
 @code{.c}
 func_t * result = libis_func_op_bigint_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief bigint の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_BIGINT`, `type = FUNC_SCALAR`, `ptype = FUNC_P_BIGINT`, `eval = libis_func_bigint_eval`, `print = libis_func_bigint_print`。
 @code{.c}
 func_t * result = libis_func_op_bigint_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_bigint_new(void)
{
  func_t *f=libis_func_builtin_new(__func_bigint);
  libis_func_builtin_p(f)->order=FUNC_ORDER_BIGINT;
  libis_func_builtin_p(f)->type=FUNC_SCALAR;
  libis_func_builtin_p(f)->ptype=FUNC_P_BIGINT;
  libis_func_builtin_p(f)->p_new=libis_func_bigint_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_bigint_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_bigint_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_bigint_cmp;
  libis_func_builtin_p(f)->eval=libis_func_bigint_eval;
  libis_func_builtin_p(f)->print=libis_func_bigint_print;
  return f;
}

//EOF
