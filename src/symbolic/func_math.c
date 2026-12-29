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

#define FR(F) (libis_func_retain(F))

///////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 - f2` (sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_sub(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_sub(), libis_func_in_real(), libis_func_real_sub(), libis_func_in_complex()
 @else
 @brief `f1 - f2` を計算（差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_sub(f1, f2);
 @endcode
 @see libis_func_in_bigint(), libis_func_bigint_sub(), libis_func_in_real(), libis_func_real_sub(), libis_func_in_complex()
 @endif
 */
func_t *libis_func_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_in_bigint(f1)  && libis_func_in_bigint(f2)) { f=libis_func_bigint_sub(FR(f1),FR(f2)); }
  else if(libis_func_in_real(f1)    && libis_func_in_real(f2))   { f=libis_func_real_sub(FR(f1),FR(f2)); }
  else if(libis_func_in_complex(f1) && libis_func_in_complex(f2)){ f=libis_func_complex_sub(FR(f1),FR(f2)); }
  else if(libis_func_in_vec(f1)     && libis_func_in_vec(f2))    { f=libis_func_vec_sub(FR(f1),FR(f2)); }
  else if(libis_func_in_mat(f1)     && libis_func_in_mat(f2))    { f=libis_func_mat_sub(FR(f1),FR(f2)); }
  else                                               { f=libis_func_add(FR(f1),libis_func_mul(libis_func_bigint_int(-1,1),FR(f2))); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse sub syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_sub_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 差の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_sub_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_sub_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"-",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"-",BLK0,BLK1,SPC);
      if(libis_strings_size(a)>0){
	g=libis_func_add_new(libis_strings_size(a));
	for(i=0; i<libis_func_asize(g); i++){
	  if(i==0 && (*libis_func_strings_at(f,0))!='-'){
	    libis_func_aset(g,i,libis_func_script(libis_strings_at(a,i)));
	  }else{
	    libis_func_aset(g,i,libis_func_mul(libis_func_bigint_int(-1,1),libis_func_script(libis_strings_at(a,i))));
	  }
	}
	g=libis_func_add_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Compute the reciprocal. The symbolic zero gives inf.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_inv(f);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_is_one(), libis_func_is_bigint(), libis_func_is_real()
 @else
 @brief 逆数を求める。記号定数 0 には inf を返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_inv(f);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_is_one(), libis_func_is_bigint(), libis_func_is_real()
 @endif
 */
func_t *libis_func_inv(func_t *f)
{
  if     (libis_func_is_zero(f))   { f=libis_func_del(f); return libis_func_inf(); }
  else if(libis_func_is_one(f))    { return f; }
  else if(libis_func_is_bigint(f)) { return libis_func_bigint_inv(f); }
  else if(libis_func_is_real(f))   { return libis_func_real_inv(f); }
  else if(libis_func_is_complex(f)){ return libis_func_complex_inv(f); }
  else return libis_func_pow(f,libis_func_bigint_int(-1,1));
}

/**
 @if en
 @brief Evaluate `f1 / f2`. For a symbolic zero divisor, return nan if the numerator is also symbolic zero and inf otherwise.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_div(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_nan(), libis_func_zero(), libis_func_inf(), libis_func_is_one()
 @else
 @brief `f1 / f2` を評価する。分母が記号定数 0 のとき、分子も記号定数 0 なら nan、それ以外は inf を返す。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_div(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_nan(), libis_func_zero(), libis_func_inf(), libis_func_is_one()
 @endif
 */
func_t *libis_func_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_is_zero(f1)   && libis_func_is_zero(f2))    { f=libis_func_nan(); }
  else if(libis_func_is_zero(f1))                          { f=libis_func_zero(); }
  else if(libis_func_is_zero(f2))                          { f=libis_func_inf(); }
  else if(libis_func_is_one(f1))                           { f=libis_func_inv(FR(f2)); }
  else if(libis_func_is_one(f2))                           { f=FR(f1); }
  else if(libis_func_in_bigint(f1)  && libis_func_in_bigint(f2)) { f=libis_func_bigint_div(FR(f1),FR(f2)); }
  else if(libis_func_in_real(f1)    && libis_func_in_real(f2))   { f=libis_func_real_div(FR(f1),FR(f2)); }
  else if(libis_func_in_complex(f1) && libis_func_in_complex(f2)){ f=libis_func_complex_div(FR(f1),FR(f2)); }
  else if(libis_func_is_var(f1)     && libis_func_is_var(f2))    { f=libis_func_var_div(FR(f1),FR(f2)); }
  else                                               { f=libis_func_mul(FR(f1),libis_func_inv(FR(f2))); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

/**
 @if en
 @brief Parse successive divisions from left to right.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_div_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 連続した除算を左から順に解析する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_div_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_div_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"/",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"/",BLK0,BLK1,SPC);
      if(libis_strings_size(a)>=2){
	g=libis_func_script(libis_strings_at(a,0));
	for(i=1; i<libis_strings_size(a); i++){
	  g=libis_func_div(g,libis_func_script(libis_strings_at(a,i)));
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief Raise f to the integer power pow.
 @param[in] f Transfer one owned reference.
 @param[in] pow Integer exponent. For a symbolic infinity, negative exponents give zero and exponent zero gives one.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_pow_n(f, pow);
 @endcode
 @see libis_func_is_nan(), libis_func_is_inf(), libis_func_is_one(), libis_func_is_zero(), libis_func_one()
 @else
 @brief 式 f を整数 pow 乗する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 整数の指数。底が記号定数の無限大なら、負の指数で 0、指数 0 で 1 を返す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_pow_n(f, pow);
 @endcode
 @see libis_func_is_nan(), libis_func_is_inf(), libis_func_is_one(), libis_func_is_zero(), libis_func_one()
 @endif
 */
func_t *libis_func_pow_n(func_t *f, int pow)
{
  func_t *g=NULL;
  if     (f==NULL)           { FUNC_ERROR_ARG1("libis_func_pow_n",f); }
  else if(libis_func_is_nan(f))    { g=FR(f); }
  else if(libis_func_is_inf(f))    { g=pow<0 ? libis_func_zero() : pow==0 ? libis_func_one() : FR(f); }
  else if(libis_func_is_one(f))    { g=FR(f); }
  else if(libis_func_is_zero(f))   { if(pow>0) { g=FR(f); } else if(pow==0){ g=libis_func_one(); } else { g=libis_func_inf(); } }
  else if(pow==0)            { g=libis_func_one(); }
  else if(pow==1)            { g=FR(f); }
  else if(libis_func_is_bigint(f)) { g=libis_func_bigint_pow_n(FR(f),pow); }
  else if(libis_func_is_real(f))   { g=libis_func_real_pow_n(FR(f),pow); }
  else if(libis_func_is_complex(f)){ g=libis_func_complex_pow_n(FR(f),pow); }
  else if(libis_func_is_var(f))    { g=libis_func_var_pow_n(FR(f),pow); }
  else if(libis_func_is_mul(f))    { g=libis_func_mul_pow_n(FR(f),pow); }
  else if(libis_func_is(f,"sqrt")) { g=libis_func_sqrt_pow_n(FR(f),pow); }
  else if(libis_func_is(f,"pow"))  { g=libis_func_new("pow"); g->a[0]=FR(f->a[0]); g->a[1]=libis_func_mul(FR(f->a[1]),libis_func_bigint_int(pow,1)); }
  else if(libis_func_has_power(f)) { long long product=(long long)libis_func_power(f)*pow;
    if(product<INT_MIN || product>INT_MAX) LIBIS_FAIL();
    g=libis_func_clone(FR(f));
    libis_func_set_power(g,(int)product); }
  else                       { g=libis_func_new("pow"); g->a[0]=FR(f); g->a[1]=libis_func_bigint_int(pow,1); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Parse pow syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_pow_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief べきの構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_pow_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_pow_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"%^",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"^",BLK0,BLK1,SPC);
      if(libis_strings_size(a)==2){
	g=libis_func_pow(libis_func_script(libis_strings_at(a,0)),libis_func_script(libis_strings_at(a,1)));
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}

/**
 @if en
 @brief Print the pow representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_pow_print(f);
 @endcode
 @see libis_func_print()
 @else
 @brief べきを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_pow_print(f);
 @endcode
 @see libis_func_print()
 @endif
 */
void libis_func_pow_print(func_t *f)
{
  printf("(");
  libis_func_print(f->a[0]);
  printf(")^");
  printf("(");
  libis_func_print(f->a[1]);
  printf(")");
}

/**
 @if en
 @brief Build the operator descriptor for pow.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_POW`, `amin = 2`, `amax = 2`, `ptype = FUNC_P_NULL`, `eval = libis_func_pow_eval`, `print = libis_func_pow_print`.
 @code{.c}
 func_t * result = libis_func_op_pow_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief pow の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_POW`, `amin = 2`, `amax = 2`, `ptype = FUNC_P_NULL`, `eval = libis_func_pow_eval`, `print = libis_func_pow_print`。
 @code{.c}
 func_t * result = libis_func_op_pow_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_pow_new(void)
{
  func_t *f=libis_func_builtin_new("pow");
  libis_func_builtin_p(f)->order=FUNC_ORDER_POW;
  libis_func_builtin_p(f)->amin=2;
  libis_func_builtin_p(f)->amax=2;
  libis_func_builtin_p(f)->ptype=FUNC_P_NULL;
  libis_func_builtin_p(f)->eval=libis_func_pow_eval;
  libis_func_builtin_p(f)->print=libis_func_pow_print;
  return f;
}

/**
 @if en
 @brief Evaluate `a ^ b` (pow).
 @param[in] a Transfer one owned reference.
 @param[in] b Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_pow(a, b);
 @endcode
 @see libis_func_arg2_new()
 @else
 @brief `a ^ b` を計算（べき）。
 @param[in] a 所有する参照を一つ渡す。
 @param[in] b 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_pow(a, b);
 @endcode
 @see libis_func_arg2_new()
 @endif
 */
func_t *libis_func_pow(func_t *a, func_t *b)
{
  return libis_func_pow_eval(libis_func_arg2_new("pow",a,b));
}

/**
 @if en
 @brief Evaluate a power. Keep integral rational exponents outside the int range symbolic to avoid changing their value.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_pow_eval(f);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_zero(), libis_func_pow_n()
 @else
 @brief べきを評価する。int に収まらない整数値の有理数指数は値を保つため式のまま残す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_pow_eval(f);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_is_zero(), libis_func_pow_n()
 @endif
 */
func_t *libis_func_pow_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL,*b=NULL;
  if(!libis_func_is(f,"pow") || libis_func_asize(f)!=2){ FUNC_ERROR_ARG1("libis_func_pow_eval",f); }
  a=libis_func_aget(f,0);
  b=libis_func_aget(f,1);
  if     (libis_func_is_zero(b))                          { g=libis_func_pow_n(FR(a),0); }
  else if(libis_func_is_one(b))                           { g=libis_func_pow_n(FR(a),1); }
  else if(libis_func_bigint_is_integer(b)){
    if(mpfr_fits_sint_p(BIGINT_NUM(libis_func_bigint_p(b)),MPFR_RNDZ)){
      g=libis_func_pow_n(FR(a),libis_func_bigint_get_si(b));
    }else{
      g=FR(f);
    }
  }
  else if(libis_func_is_real(a)    && libis_func_is_real(b))    { g=libis_func_real_pow(FR(a),FR(b)); }
  else if(libis_func_is_real(a)    && libis_func_in_real(b))    { g=libis_func_real_pow(FR(a),FR(b)); }
  else if(libis_func_in_real(a)    && libis_func_is_real(b))    { g=libis_func_real_pow(FR(a),FR(b)); }
  else if(libis_func_is_complex(a) && libis_func_is_complex(b)) { g=libis_func_complex_pow(FR(a),FR(b)); }
  else if(libis_func_is_complex(a) && libis_func_in_complex(b)) { g=libis_func_complex_pow(FR(a),FR(b)); }
  else if(libis_func_in_complex(a) && libis_func_is_complex(b)) { g=libis_func_complex_pow(FR(a),FR(b)); }
  else if(libis_func_is_real(a)    && libis_func_is_number(b))  { g=libis_func_pow(FR(a),libis_func_evalf(FR(b))); }
  else if(libis_func_is_complex(a) && libis_func_is_number(b))  { g=libis_func_pow(FR(a),libis_func_evalf(FR(b))); }
  else if(libis_func_is_number(a)  && libis_func_is_real(b))    { g=libis_func_pow(libis_func_evalf(FR(a)),FR(b)); }
  else if(libis_func_is_number(a)  && libis_func_is_complex(b)) { g=libis_func_pow(libis_func_evalf(FR(a)),FR(b)); }
  else                                              { g=FR(f); }
  f=libis_func_del(f);
  return g;  
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sqrt(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_sqrt(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief sqrt(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_sqrt(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_sqrt(func_t *f)
{
  return libis_func_sqrt_eval(libis_func_arg1_new("sqrt",f));
}

/**
 @if en
 @brief Evaluate sqrt and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_sqrt_eval(f);
 @endcode
 @see libis_func_is(), libis_func_aget(), libis_func_is_zero(), libis_func_zero(), libis_func_is_one()
 @else
 @brief sqrt を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_sqrt_eval(f);
 @endcode
 @see libis_func_is(), libis_func_aget(), libis_func_is_zero(), libis_func_zero(), libis_func_is_one()
 @endif
 */
func_t *libis_func_sqrt_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"sqrt")){ FUNC_ERROR_ARG1("libis_func_sqrt_eval",f); }
  a=libis_func_aget(f,0);
  if     (libis_func_is_zero(a))                        { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_one(a))                         { g=libis_func_one(); }
  else if(libis_func_is_real(a) && libis_rget_sgn(a->p.rm)>=0){ g=libis_func_real();    libis_rsqrt_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_rget_sgn(a->p.rm)<0) { g=libis_func_complex(); libis_csqrt_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a))                     { g=libis_func_complex(); libis_csqrt_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                                            { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Simplify an integer power of a square root.
 @param[in] f Transfer one owned reference.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_sqrt_pow_n(f, pow);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_one(), libis_func_pow_n(), libis_func_mul()
 @else
 @brief 平方根の整数乗を簡約する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_sqrt_pow_n(f, pow);
 @endcode
 @see libis_func_is(), libis_func_power(), libis_func_one(), libis_func_pow_n(), libis_func_mul()
 @endif
 */
func_t *libis_func_sqrt_pow_n(func_t *f, int pow)
{
  int p;
  func_t *g=NULL;
  if(libis_func_is(f,"sqrt")){
    long long product=(long long)libis_func_power(f)*pow;
    if(product<INT_MIN || product>INT_MAX) LIBIS_FAIL();
    p=(int)product;
    if(p==0){ g=libis_func_one(); }
    else if(p%2==0){ g=libis_func_pow_n(FR(f->a[0]),p/2); }
    else if(p>0)        { g=libis_func_mul(libis_func_pow_n(FR(f->a[0]),p/2),libis_func_sqrt(FR(f->a[0]))); }
    else                { g=libis_func_mul(libis_func_pow_n(FR(f->a[0]),(p-1)/2),libis_func_sqrt(FR(f->a[0]))); }
  }else{ FUNC_ERROR_ARG1("libis_func_sqrt_pow_n",f); }
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate exp(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_exp(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief exp(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_exp(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_exp(func_t *f)
{
  return libis_func_exp_eval(libis_func_arg1_new("exp",f));
}

/**
 @if en
 @brief Evaluate exp and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_exp_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @else
 @brief exp を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_exp_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_exp_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"exp")){ FUNC_ERROR_ARG1("libis_func_exp_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_one(); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rexp_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_cexp_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate log(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_log(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief log(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_log(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_log(func_t *f)
{
  return libis_func_log_eval(libis_func_arg1_new("log",f));
}

/**
 @if en
 @brief Evaluate log and apply the stored integer power when simplified. Zero gives symbolic infinity before exponentiation.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_log_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_inf(), libis_func_is_one(), libis_func_zero()
 @else
 @brief log を評価し、簡約時に格納されている整数指数を適用する。零の対数はべき乗の前に記号定数の無限大とする。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_log_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_inf(), libis_func_is_one(), libis_func_zero()
 @endif
 */
func_t *libis_func_log_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"log")){ FUNC_ERROR_ARG1("libis_func_log_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a))                        { g=libis_func_pow_n(libis_func_inf(),libis_func_power(f)); }
  else if(libis_func_is_one(a))                         { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_rget_sgn(a->p.rm)==0){ g=libis_func_pow_n(libis_func_inf(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_rget_sgn(a->p.rm)>0) { g=libis_func_real();    libis_rlog_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_rget_sgn(a->p.rm)<0) { g=libis_func_complex(); libis_clog_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a))                     { g=libis_func_complex(); libis_clog_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                                            { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sin(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_sin(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief sin(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_sin(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_sin(func_t *f)
{
  return libis_func_sin_eval(libis_func_arg1_new("sin",f));
}

/**
 @if en
 @brief Evaluate sin and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_sin_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief sin を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_sin_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_sin_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"sin")){ FUNC_ERROR_ARG1("libis_func_sin_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rsin_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_csin_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate cos(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_cos(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief cos(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_cos(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_cos(func_t *f)
{
  return libis_func_cos_eval(libis_func_arg1_new("cos",f));
}

/**
 @if en
 @brief Evaluate cos and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_cos_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @else
 @brief cos を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_cos_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_cos_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"cos")){ FUNC_ERROR_ARG1("libis_func_cos_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_one();  }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rcos_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_ccos_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate tan(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_tan(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief tan(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_tan(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_tan(func_t *f)
{
  return libis_func_tan_eval(libis_func_arg1_new("tan",f));
}

/**
 @if en
 @brief Evaluate tan and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_tan_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief tan を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_tan_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_tan_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"tan")){ FUNC_ERROR_ARG1("libis_func_tan_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f));  }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rtan_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_ctan_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate asin(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_asin(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief asin(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_asin(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_asin(func_t *f)
{
  return libis_func_asin_eval(libis_func_arg1_new("asin",f));
}

/**
 @if en
 @brief Evaluate asin and apply the stored integer power when simplified. Use complex arithmetic for real nodes outside [−1, 1].
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_asin_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @else
 @brief asin を評価し、簡約時に格納されている整数指数を適用する。区間 [−1, 1] 外の実数ノードには複素演算を使う。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_asin_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @endif
 */
func_t *libis_func_asin_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"asin")){ FUNC_ERROR_ARG1("libis_func_asin_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_le_rd(a->p.rm,1) && libis_ge_rd(a->p.rm,-1))
                             { g=libis_func_real();    libis_rasin_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_complex(); libis_casin_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_casin_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate acos(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_acos(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief acos(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_acos(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_acos(func_t *f)
{
  return libis_func_acos_eval(libis_func_arg1_new("acos",f));
}

/**
 @if en
 @brief Evaluate acos and apply the stored integer power when simplified. Use complex arithmetic for real nodes outside [−1, 1].
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_acos_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_one(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @else
 @brief acos を評価し、簡約時に格納されている整数指数を適用する。区間 [−1, 1] 外の実数ノードには複素演算を使う。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_acos_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_one(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @endif
 */
func_t *libis_func_acos_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"acos")){ FUNC_ERROR_ARG1("libis_func_acos_eval",f); }
  a=f->a[0];
  if     (libis_func_is_one(a))    { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_le_rd(a->p.rm,1) && libis_ge_rd(a->p.rm,-1))
                             { g=libis_func_real();    libis_racos_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_complex(); libis_cacos_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_cacos_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate atan(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_atan(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief atan(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_atan(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_atan(func_t *f)
{
  return libis_func_atan_eval(libis_func_arg1_new("atan",f));
}

/**
 @if en
 @brief Evaluate atan and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_atan_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief atan を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_atan_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_atan_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"atan")){ FUNC_ERROR_ARG1("libis_func_atan_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_ratan_r  (g->p.rm,   a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_catan_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sinh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_sinh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief sinh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_sinh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_sinh(func_t *f)
{
  return libis_func_sinh_eval(libis_func_arg1_new("sinh",f));
}

/**
 @if en
 @brief Evaluate sinh and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_sinh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief sinh を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_sinh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_sinh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"sinh")){ FUNC_ERROR_ARG1("libis_func_sinh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f));  }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rsinh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_csinh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate cosh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_cosh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief cosh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_cosh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_cosh(func_t *f)
{
  return libis_func_cosh_eval(libis_func_arg1_new("cosh",f));
}

/**
 @if en
 @brief Evaluate cosh and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_cosh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @else
 @brief cosh を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_cosh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_one(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_cosh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"cosh")){ FUNC_ERROR_ARG1("libis_func_cosh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_one(); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rcosh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_ccosh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate tanh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_tanh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief tanh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_tanh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_tanh(func_t *f)
{
  return libis_func_tanh_eval(libis_func_arg1_new("tanh",f));
}

/**
 @if en
 @brief Evaluate tanh and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_tanh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief tanh を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_tanh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_tanh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"tanh")){ FUNC_ERROR_ARG1("libis_func_tanh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rtanh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_ctanh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate asinh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_asinh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief asinh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_asinh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_asinh(func_t *f)
{
  return libis_func_asinh_eval(libis_func_arg1_new("asinh",f));
}

/**
 @if en
 @brief Evaluate asinh and apply the stored integer power when simplified.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_asinh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @else
 @brief asinh を評価し、簡約時に格納されている整数指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_asinh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_func_real()
 @endif
 */
func_t *libis_func_asinh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"asinh")){ FUNC_ERROR_ARG1("libis_func_asinh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a)) { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_real();    libis_rasinh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_casinh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate acosh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_acosh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief acosh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_acosh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_acosh(func_t *f)
{
  return libis_func_acosh_eval(libis_func_arg1_new("acosh",f));
}

/**
 @if en
 @brief Evaluate acosh and apply the stored integer power when simplified. Use complex arithmetic for real nodes below one.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_acosh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_one(), libis_func_zero(), libis_func_is_real(), libis_ge_rd()
 @else
 @brief acosh を評価し、簡約時に格納されている整数指数を適用する。1 未満の実数ノードには複素演算を使う。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_acosh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_one(), libis_func_zero(), libis_func_is_real(), libis_ge_rd()
 @endif
 */
func_t *libis_func_acosh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"acosh")){ FUNC_ERROR_ARG1("libis_func_acosh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_one(a))    { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_ge_rd(a->p.rm,1))
                             { g=libis_func_real();    libis_racosh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_complex(); libis_cacosh_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_cacosh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate atanh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_atanh(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief atanh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_atanh(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_atanh(func_t *f)
{
  return libis_func_atanh_eval(libis_func_arg1_new("atanh",f));
}

/**
 @if en
 @brief Evaluate atanh and apply the stored integer power when simplified. Use complex arithmetic for real nodes outside [−1, 1].
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_atanh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @else
 @brief atanh を評価し、簡約時に格納されている整数指数を適用する。区間 [−1, 1] 外の実数ノードには複素演算を使う。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_atanh_eval(f);
 @endcode
 @see libis_func_is(), libis_func_is_zero(), libis_func_zero(), libis_func_is_real(), libis_le_rd()
 @endif
 */
func_t *libis_func_atanh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!libis_func_is(f,"atanh")){ FUNC_ERROR_ARG1("libis_func_atanh_eval",f); }
  a=f->a[0];
  if     (libis_func_is_zero(a))   { g=libis_func_pow_n(libis_func_zero(),libis_func_power(f)); }
  else if(libis_func_is_real(a) && libis_le_rd(a->p.rm,1) && libis_ge_rd(a->p.rm,-1))
                             { g=libis_func_real();    libis_ratanh_r  (g->p.rm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_real(a))   { g=libis_func_complex(); libis_catanh_r(g->p.cm,a->p.rm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else if(libis_func_is_complex(a)){ g=libis_func_complex(); libis_catanh_c(g->p.cm,a->p.cm); g=libis_func_eval(g); g=libis_func_pow_n(g,libis_func_power(f)); }
  else                       { g=FR(f); }
  f=libis_func_del(f);
  return g;
}

//EOF
