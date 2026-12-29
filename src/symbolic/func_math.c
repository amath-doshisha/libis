/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) (func_retain(F))

///////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 - f2` (sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_sub(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_sub(), func_in_real(), func_real_sub(), func_in_complex()
 @else
 @brief `f1 - f2` を計算（差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_sub(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_sub(), func_in_real(), func_real_sub(), func_in_complex()
 @endif
 */
func_t *func_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_in_bigint(f1)  && func_in_bigint(f2)) { f=func_bigint_sub(FR(f1),FR(f2)); }
  else if(func_in_real(f1)    && func_in_real(f2))   { f=func_real_sub(FR(f1),FR(f2)); }
  else if(func_in_complex(f1) && func_in_complex(f2)){ f=func_complex_sub(FR(f1),FR(f2)); }
  else if(func_in_vec(f1)     && func_in_vec(f2))    { f=func_vec_sub(FR(f1),FR(f2)); }
  else if(func_in_mat(f1)     && func_in_mat(f2))    { f=func_mat_sub(FR(f1),FR(f2)); }
  else                                               { f=func_add(FR(f1),func_mul(func_bigint_int(-1,1),FR(f2))); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse sub syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_sub_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 差の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_sub_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_sub_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"-",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"-",BLK0,BLK1,SPC);
      if(strings_size(a)>0){
	g=func_add_new(strings_size(a));
	for(i=0; i<func_asize(g); i++){
	  if(i==0 && (*func_strings_at(f,0))!='-'){
	    func_aset(g,i,func_script(strings_at(a,i)));
	  }else{
	    func_aset(g,i,func_mul(func_bigint_int(-1,1),func_script(strings_at(a,i))));
	  }
	}
	g=func_add_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate inv(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = func_inv(f);
 @endcode
 @see func_is_zero(), func_del(), func_is_one(), func_is_bigint(), func_is_real()
 @else
 @brief inv(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = func_inv(f);
 @endcode
 @see func_is_zero(), func_del(), func_is_one(), func_is_bigint(), func_is_real()
 @endif
 */
func_t *func_inv(func_t *f)
{
  if     (func_is_zero(f))   { f=func_del(f); return func_inf(); }
  else if(func_is_one(f))    { return f; }
  else if(func_is_bigint(f)) { return func_bigint_inv(f); }
  else if(func_is_real(f))   { return func_real_inv(f); }
  else if(func_is_complex(f)){ return func_complex_inv(f); }
  else return func_pow(f,func_bigint_int(-1,1));
}

/**
 @if en
 @brief Evaluate `f1 / f2` (div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding. Return expressions include `f`.
 @code{.c}
 func_t * result = func_div(f1, f2);
 @endcode
 @see func_is_zero(), func_nan(), func_zero(), func_inf(), func_is_one()
 @else
 @brief `f1 / f2` を計算（商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_div(f1, f2);
 @endcode
 @see func_is_zero(), func_nan(), func_zero(), func_inf(), func_is_one()
 @endif
 */
func_t *func_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_is_zero(f1)   && func_is_zero(f2))    { f=func_nan(); }
  else if(func_is_zero(f1))                          { f=func_zero(); }
  else if(func_is_zero(f2))                          { f=func_inf(); }
  else if(func_is_one(f1))                           { f=func_inv(FR(f2)); }
  else if(func_is_one(f2))                           { f=FR(f1); }
  else if(func_in_bigint(f1)  && func_in_bigint(f2)) { f=func_bigint_div(FR(f1),FR(f2)); }
  else if(func_in_real(f1)    && func_in_real(f2))   { f=func_real_div(FR(f1),FR(f2)); }
  else if(func_in_complex(f1) && func_in_complex(f2)){ f=func_complex_div(FR(f1),FR(f2)); }
  else if(func_is_var(f1)     && func_is_var(f2))    { f=func_var_div(FR(f1),FR(f2)); }
  else                                               { f=func_mul(FR(f1),func_inv(FR(f2))); }
  f1=func_del(f1);
  f2=func_del(f2); 
  return f;
}

/**
 @if en
 @brief Parse div syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_div_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 商の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_div_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_div_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"/",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"/",BLK0,BLK1,SPC);
      if(strings_size(a)>=2){
	g=func_script(strings_at(a,0));
	for(i=1; i<strings_size(a); i++){
	  g=func_div(g,func_script(strings_at(a,i)));
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: pow n.
 @param[in] f Transfer one owned reference.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `g`.
 @code{.c}
 func_t * result = func_pow_n(f, pow);
 @endcode
 @see func_is_nan(), func_is_inf(), func_is_one(), func_is_zero(), func_one()
 @else
 @brief 数式処理のべき・整数指数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_pow_n(f, pow);
 @endcode
 @see func_is_nan(), func_is_inf(), func_is_one(), func_is_zero(), func_one()
 @endif
 */
func_t *func_pow_n(func_t *f, int pow)
{
  func_t *g=NULL;
  if     (f==NULL)           { FUNC_ERROR_ARG1("func_pow_n",f); }
  else if(func_is_nan(f))    { g=FR(f); }
  else if(func_is_inf(f))    { g=FR(f); }
  else if(func_is_one(f))    { g=FR(f); }
  else if(func_is_zero(f))   { if(pow>0) { g=FR(f); } else if(pow==0){ g=func_one(); } else { g=func_inf(); } }
  else if(pow==0)            { g=func_one(); }
  else if(pow==1)            { g=FR(f); }
  else if(func_is_bigint(f)) { g=func_bigint_pow_n(FR(f),pow); }
  else if(func_is_real(f))   { g=func_real_pow_n(FR(f),pow); }
  else if(func_is_complex(f)){ g=func_complex_pow_n(FR(f),pow); }
  else if(func_is_var(f))    { g=func_var_pow_n(FR(f),pow); }
  else if(func_is_mul(f))    { g=func_mul_pow_n(FR(f),pow); }
  else if(func_is(f,"sqrt")) { g=func_sqrt_pow_n(FR(f),pow); }
  else if(func_is(f,"pow"))  { g=func_new("pow"); g->a[0]=FR(f->a[0]); g->a[1]=func_mul(FR(f->a[1]),func_bigint_int(pow,1)); }
  else if(func_has_power(f)) { g=func_clone(FR(f)); func_set_power(g,func_power(g)*pow); }
  else                       { g=func_new("pow"); g->a[0]=FR(f); g->a[1]=func_bigint_int(pow,1); }
  f=func_del(f);
  return g;
}

/**
 @if en
 @brief Parse pow syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_pow_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief べきの構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_pow_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_pow_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"%^",BLK0,BLK1)){
      a=strings_split(func_strings_at(f,0),"^",BLK0,BLK1,SPC);
      if(strings_size(a)==2){
	g=func_pow(func_script(strings_at(a,0)),func_script(strings_at(a,1)));
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}

/**
 @if en
 @brief Print the pow representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_pow_print(f);
 @endcode
 @see func_print()
 @else
 @brief べきを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_pow_print(f);
 @endcode
 @see func_print()
 @endif
 */
void func_pow_print(func_t *f)
{
  printf("(");
  func_print(f->a[0]);
  printf(")^");
  printf("(");
  func_print(f->a[1]);
  printf(")");
}

/**
 @if en
 @brief Build the operator descriptor for pow.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_POW`, `amin = 2`, `amax = 2`, `ptype = FUNC_P_NULL`, `eval = func_pow_eval`, `print = func_pow_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_pow_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief pow の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_POW`, `amin = 2`, `amax = 2`, `ptype = FUNC_P_NULL`, `eval = func_pow_eval`, `print = func_pow_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_pow_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_pow_new(void)
{
  func_t *f=func_builtin_new("pow");
  func_builtin_p(f)->order=FUNC_ORDER_POW;
  func_builtin_p(f)->amin=2;
  func_builtin_p(f)->amax=2;
  func_builtin_p(f)->ptype=FUNC_P_NULL;
  func_builtin_p(f)->eval=func_pow_eval;
  func_builtin_p(f)->print=func_pow_print;
  return f;
}

/**
 @if en
 @brief Evaluate `a ^ b` (pow).
 @param[in] a Transfer one owned reference.
 @param[in] b Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_pow(a, b);
 @endcode
 @see func_arg2_new()
 @else
 @brief `a ^ b` を計算（べき）。
 @param[in] a 所有する参照を一つ渡す。
 @param[in] b 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_pow(a, b);
 @endcode
 @see func_arg2_new()
 @endif
 */
func_t *func_pow(func_t *a, func_t *b)
{
  return func_pow_eval(func_arg2_new("pow",a,b));
}

/**
 @if en
 @brief Evaluate or simplify pow.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding. Return expressions include `g`.
 @code{.c}
 func_t * result = func_pow_eval(f);
 @endcode
 @see func_is(), func_asize(), func_aget(), func_is_zero(), func_pow_n()
 @else
 @brief べきを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_pow_eval(f);
 @endcode
 @see func_is(), func_asize(), func_aget(), func_is_zero(), func_pow_n()
 @endif
 */
func_t *func_pow_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL,*b=NULL;
  if(!func_is(f,"pow") || func_asize(f)!=2){ FUNC_ERROR_ARG1("func_pow_eval",f); }
  a=func_aget(f,0);
  b=func_aget(f,1);
  if     (func_is_zero(b))                          { g=func_pow_n(FR(a),0); }
  else if(func_is_one(b))                           { g=func_pow_n(FR(a),1); }
  else if(func_bigint_is_integer(b))                { g=func_pow_n(FR(a),func_bigint_get_si(b)); }
  else if(func_is_real(a)    && func_is_real(b))    { g=func_real_pow(FR(a),FR(b)); }
  else if(func_is_real(a)    && func_in_real(b))    { g=func_real_pow(FR(a),FR(b)); }
  else if(func_in_real(a)    && func_is_real(b))    { g=func_real_pow(FR(a),FR(b)); }
  else if(func_is_complex(a) && func_is_complex(b)) { g=func_complex_pow(FR(a),FR(b)); }
  else if(func_is_complex(a) && func_in_complex(b)) { g=func_complex_pow(FR(a),FR(b)); }
  else if(func_in_complex(a) && func_is_complex(b)) { g=func_complex_pow(FR(a),FR(b)); }
  else if(func_is_real(a)    && func_is_number(b))  { g=func_pow(FR(a),func_evalf(FR(b))); }
  else if(func_is_complex(a) && func_is_number(b))  { g=func_pow(FR(a),func_evalf(FR(b))); }
  else if(func_is_number(a)  && func_is_real(b))    { g=func_pow(func_evalf(FR(a)),FR(b)); }
  else if(func_is_number(a)  && func_is_complex(b)) { g=func_pow(func_evalf(FR(a)),FR(b)); }
  else                                              { g=FR(f); }
  f=func_del(f);
  return g;  
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sqrt(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_sqrt(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief sqrt(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_sqrt(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_sqrt(func_t *f)
{
  return func_sqrt_eval(func_arg1_new("sqrt",f));
}

/**
 @if en
 @brief Evaluate or simplify sqrt.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_sqrt_eval(f);
 @endcode
 @see func_is(), func_aget(), func_is_zero(), func_zero(), func_is_one()
 @else
 @brief 平方根を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_sqrt_eval(f);
 @endcode
 @see func_is(), func_aget(), func_is_zero(), func_zero(), func_is_one()
 @endif
 */
func_t *func_sqrt_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"sqrt")){ FUNC_ERROR_ARG1("func_sqrt_eval",f); }
  a=func_aget(f,0);
  if     (func_is_zero(a))                        { g=func_zero(); }
  else if(func_is_one(a))                         { g=func_one(); }
  else if(func_is_real(a) && rget_sgn(a->p.rm)>=0){ g=func_real();    rsqrt_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a) && rget_sgn(a->p.rm)<0) { g=func_complex(); csqrt_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a))                     { g=func_complex(); csqrt_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); } 
  else                                            { g=FR(f); }
  f=func_del(f);
  return g;
}

/**
 @if en
 @brief Symbolic expressions: sqrt pow n.
 @param[in] f Transfer one owned reference.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_sqrt_pow_n(f, pow);
 @endcode
 @see func_is(), func_power(), func_one(), func_pow_n(), func_mul()
 @else
 @brief 数式処理の平方根・べき・整数指数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_sqrt_pow_n(f, pow);
 @endcode
 @see func_is(), func_power(), func_one(), func_pow_n(), func_mul()
 @endif
 */
func_t *func_sqrt_pow_n(func_t *f, int pow)
{
  int p;
  func_t *g=NULL;
  if(func_is(f,"sqrt")){
    p=func_power(f)*pow;
    if(p==0){ g=func_one(); }
    else if(abs(p)%2==0){ g=func_pow_n(FR(f->a[0]),p/2); }
    else if(p>0)        { g=func_mul(func_pow_n(FR(f->a[0]),p/2),func_sqrt(FR(f->a[0]))); }
    else                { g=func_mul(func_pow_n(FR(f->a[0]),(p-1)/2),func_sqrt(FR(f->a[0]))); }
  }else{ FUNC_ERROR_ARG1("func_sqrt_pow_n",f); }
  f=func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate exp(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_exp(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief exp(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_exp(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_exp(func_t *f)
{
  return func_exp_eval(func_arg1_new("exp",f));
}

/**
 @if en
 @brief Evaluate or simplify exp.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_exp_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @else
 @brief 指数関数を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_exp_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @endif
 */
func_t *func_exp_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"exp")){ FUNC_ERROR_ARG1("func_exp_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_one(); }
  else if(func_is_real(a))   { g=func_real();    rexp_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); cexp_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate log(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_log(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief log(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_log(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_log(func_t *f)
{
  return func_log_eval(func_arg1_new("log",f));
}

/**
 @if en
 @brief Evaluate or simplify log.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_log_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_inf(), func_is_one(), func_zero()
 @else
 @brief 対数を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_log_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_inf(), func_is_one(), func_zero()
 @endif
 */
func_t *func_log_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"log")){ FUNC_ERROR_ARG1("func_log_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a))                        { g=func_inf(); }
  else if(func_is_one(a))                         { g=func_zero(); }
  else if(func_is_real(a) && rget_sgn(a->p.rm)==0){ g=func_inf(); }
  else if(func_is_real(a) && rget_sgn(a->p.rm)>0) { g=func_real();    rlog_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a) && rget_sgn(a->p.rm)<0) { g=func_complex(); clog_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a))                     { g=func_complex(); clog_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                                            { g=FR(f); }
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sin(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_sin(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief sin(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_sin(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_sin(func_t *f)
{
  return func_sin_eval(func_arg1_new("sin",f));
}

/**
 @if en
 @brief Evaluate or simplify sin.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_sin_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief sinを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_sin_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_sin_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"sin")){ FUNC_ERROR_ARG1("func_sin_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero(); }
  else if(func_is_real(a))   { g=func_real();    rsin_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); csin_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate cos(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_cos(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief cos(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_cos(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_cos(func_t *f)
{
  return func_cos_eval(func_arg1_new("cos",f));
}

/**
 @if en
 @brief Evaluate or simplify cos.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_cos_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @else
 @brief cosを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_cos_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @endif
 */
func_t *func_cos_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"cos")){ FUNC_ERROR_ARG1("func_cos_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_one();  }
  else if(func_is_real(a))   { g=func_real();    rcos_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); ccos_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate tan(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_tan(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief tan(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_tan(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_tan(func_t *f)
{
  return func_tan_eval(func_arg1_new("tan",f));
}

/**
 @if en
 @brief Evaluate or simplify tan.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_tan_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief tanを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_tan_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_tan_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"tan")){ FUNC_ERROR_ARG1("func_tan_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero();  }
  else if(func_is_real(a))   { g=func_real();    rtan_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); ctan_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate asin(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_asin(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief asin(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_asin(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_asin(func_t *f)
{
  return func_asin_eval(func_arg1_new("asin",f));
}

/**
 @if en
 @brief Evaluate or simplify asin.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_asin_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), le_rd()
 @else
 @brief asinを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_asin_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), le_rd()
 @endif
 */
func_t *func_asin_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"asin")){ FUNC_ERROR_ARG1("func_asin_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero(); }
  else if(func_is_real(a) && le_rd(a->p.rm,1) && ge_rd(a->p.rm,-1))
                             { g=func_real();    rasin_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a))   { g=func_complex(); casin_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); casin_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate acos(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_acos(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief acos(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_acos(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_acos(func_t *f)
{
  return func_acos_eval(func_arg1_new("acos",f));
}

/**
 @if en
 @brief Evaluate or simplify acos.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_acos_eval(f);
 @endcode
 @see func_is(), func_is_one(), func_zero(), func_is_real(), le_rd()
 @else
 @brief acosを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_acos_eval(f);
 @endcode
 @see func_is(), func_is_one(), func_zero(), func_is_real(), le_rd()
 @endif
 */
func_t *func_acos_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"acos")){ FUNC_ERROR_ARG1("func_acos_eval",f); }
  a=f->a[0];
  if     (func_is_one(a))    { g=func_zero(); }
  else if(func_is_real(a) && le_rd(a->p.rm,1) && ge_rd(a->p.rm,-1))
                             { g=func_real();    racos_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a))   { g=func_complex(); cacos_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); cacos_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate atan(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_atan(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief atan(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_atan(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_atan(func_t *f)
{
  return func_atan_eval(func_arg1_new("atan",f));
}

/**
 @if en
 @brief Evaluate or simplify atan.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_atan_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief atanを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_atan_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_atan_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"atan")){ FUNC_ERROR_ARG1("func_atan_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero(); }
  else if(func_is_real(a))   { g=func_real();    ratan_r  (g->p.rm,   a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); catan_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate sinh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_sinh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief sinh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_sinh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_sinh(func_t *f)
{
  return func_sinh_eval(func_arg1_new("sinh",f));
}

/**
 @if en
 @brief Evaluate or simplify sinh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_sinh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief sinhを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_sinh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_sinh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"sinh")){ FUNC_ERROR_ARG1("func_sinh_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero();  }
  else if(func_is_real(a))   { g=func_real();    rsinh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); csinh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate cosh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_cosh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief cosh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_cosh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_cosh(func_t *f)
{
  return func_cosh_eval(func_arg1_new("cosh",f));
}

/**
 @if en
 @brief Evaluate or simplify cosh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_cosh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @else
 @brief coshを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_cosh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_one(), func_is_real(), func_real()
 @endif
 */
func_t *func_cosh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"cosh")){ FUNC_ERROR_ARG1("func_cosh_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_one(); }
  else if(func_is_real(a))   { g=func_real();    rcosh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); ccosh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate tanh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_tanh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief tanh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_tanh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_tanh(func_t *f)
{
  return func_tanh_eval(func_arg1_new("tanh",f));
}

/**
 @if en
 @brief Evaluate or simplify tanh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_tanh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief tanhを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_tanh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_tanh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"tanh")){ FUNC_ERROR_ARG1("func_tanh_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero(); }
  else if(func_is_real(a))   { g=func_real();    rtanh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); ctanh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate asinh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_asinh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief asinh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_asinh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_asinh(func_t *f)
{
  return func_asinh_eval(func_arg1_new("asinh",f));
}

/**
 @if en
 @brief Evaluate or simplify asinh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_asinh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @else
 @brief asinhを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_asinh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), func_real()
 @endif
 */
func_t *func_asinh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"asinh")){ FUNC_ERROR_ARG1("func_asinh_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a)) { g=func_zero(); }
  else if(func_is_real(a))   { g=func_real();    rasinh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); casinh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate acosh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_acosh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief acosh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_acosh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_acosh(func_t *f)
{
  return func_acosh_eval(func_arg1_new("acosh",f));
}

/**
 @if en
 @brief Evaluate or simplify acosh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_acosh_eval(f);
 @endcode
 @see func_is(), func_is_one(), func_zero(), func_is_real(), ge_rd()
 @else
 @brief acoshを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_acosh_eval(f);
 @endcode
 @see func_is(), func_is_one(), func_zero(), func_is_real(), ge_rd()
 @endif
 */
func_t *func_acosh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"acosh")){ FUNC_ERROR_ARG1("func_acosh_eval",f); }
  a=f->a[0];
  if     (func_is_one(a))    { g=func_zero(); }
  else if(func_is_real(a) && ge_rd(a->p.rm,1))
                             { g=func_real();    racosh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a))   { g=func_complex(); cacosh_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); cacosh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Form and evaluate atanh(f).
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = func_atanh(f);
 @endcode
 @see func_arg1_new()
 @else
 @brief atanh(f) の式を構成して評価。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = func_atanh(f);
 @endcode
 @see func_arg1_new()
 @endif
 */
func_t *func_atanh(func_t *f)
{
  return func_atanh_eval(func_arg1_new("atanh",f));
}

/**
 @if en
 @brief Evaluate or simplify atanh.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_atanh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), le_rd()
 @else
 @brief atanhを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_atanh_eval(f);
 @endcode
 @see func_is(), func_is_zero(), func_zero(), func_is_real(), le_rd()
 @endif
 */
func_t *func_atanh_eval(func_t *f)
{
  func_t *g=NULL,*a=NULL;
  if(!func_is(f,"atanh")){ FUNC_ERROR_ARG1("func_atanh_eval",f); }
  a=f->a[0];
  if     (func_is_zero(a))   { g=func_zero(); }
  else if(func_is_real(a) && le_rd(a->p.rm,1) && ge_rd(a->p.rm,-1))
                             { g=func_real();    ratanh_r  (g->p.rm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_real(a))   { g=func_complex(); catanh_r(g->p.cm,a->p.rm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else if(func_is_complex(a)){ g=func_complex(); catanh_c(g->p.cm,a->p.cm); g=func_eval(g); g=func_pow_n(g,func_power(f)); }
  else                       { g=FR(f); }
  f=func_del(f);
  return g;
}

//EOF
