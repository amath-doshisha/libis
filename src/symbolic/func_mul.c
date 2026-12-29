/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<limits.h>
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
#define FGET_SP(f) (libis_func_get_split_part(f))
#define FGET_NB(f) (libis_func_get_number_part(f))

//////////////////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse mul syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_mul_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 積の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_mul_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_mul_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"%*",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"*",BLK0,BLK1,SPC);
      if(libis_strings_size(a)>0){
	g=libis_func_mul_new(libis_strings_size(a));
	for(i=0; i<libis_func_asize(g); i++){
	  libis_func_aset(g,i,libis_func_script(libis_strings_at(a,i)));
	}
	g=libis_func_mul_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}



/////////////////////////////////////

static char *__func_mul="mul";

///////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for mul.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_MUL`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = libis_func_mul_eval`, `print = libis_func_mul_print`.
 @code{.c}
 func_t * result = libis_func_op_mul_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief mul の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_MUL`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = libis_func_mul_eval`, `print = libis_func_mul_print`。
 @code{.c}
 func_t * result = libis_func_op_mul_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_mul_new(void)
{
  func_t *f=libis_func_builtin_new(__func_mul);
  libis_func_builtin_p(f)->order=FUNC_ORDER_MUL;
  libis_func_builtin_p(f)->amax=FUNC_NOLIMIT;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_mul_eval;
  libis_func_builtin_p(f)->print=libis_func_mul_print;
  return f;
}

///////////////////////////////////

/**
 @if en
 @brief Print the mul representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_mul_print(f);
 @endcode
 @see libis_func_power(), libis_func_asize(), libis_func_is_one(), libis_func_aget(), libis_func_is_bigint()
 @else
 @brief 積を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_mul_print(f);
 @endcode
 @see libis_func_power(), libis_func_asize(), libis_func_is_one(), libis_func_aget(), libis_func_is_bigint()
 @endif
 */
void libis_func_mul_print(func_t *f)
{
  int i;
  if(libis_func_power(f)!=1) printf("(");
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_is_one(libis_func_aget(f,i))){} // do nothing
    else if(i==0 && libis_func_is_bigint(libis_func_aget(f,i)) && libis_bigint_is_neg_one(libis_func_bigint_p(libis_func_aget(f,i)))){ printf("-"); }
    else{
      if(libis_func_is_add(libis_func_aget(f,i)) && libis_func_power(libis_func_aget(f,i))==1) printf("(");
      if(libis_func_is_mul(libis_func_aget(f,i))) printf("(");
      libis_func_print(libis_func_aget(f,i));
      if(libis_func_is_add(libis_func_aget(f,i)) && libis_func_power(libis_func_aget(f,i))==1) printf(")");
      if(libis_func_is_mul(libis_func_aget(f,i))) printf(")");
      if(i<(libis_func_asize(f))-1) printf("*");
    }
  }
  if(libis_func_power(f)!=1) printf(")");
  libis_func_print_hat(libis_func_power(f));
}

///////////////////////////////////


/**
 @if en
 @brief Test for mul.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_mul(f);
 @endcode
 @see func_mul.c
 @else
 @brief 積かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_mul(f);
 @endcode
 @see func_mul.c
 @endif
 */
int libis_func_is_mul(func_t *f)
{
  return libis_func_is(f,__func_mul);
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Return a two-element list containing the base and exponent.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mul_split_pow_list(f);
 @endcode
 @see libis_func_list(), libis_func_is(), libis_func_aset(), libis_func_aget(), libis_func_has_power()
 @else
 @brief 底と指数をこの順に格納した 2 要素のリストを返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mul_split_pow_list(f);
 @endcode
 @see libis_func_list(), libis_func_is(), libis_func_aset(), libis_func_aget(), libis_func_has_power()
 @endif
 */
func_t *libis_func_mul_split_pow_list(func_t *f)
{
  func_t *g=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("libis_func_mul_split_pow_list",f); }
  g=libis_func_list(2);
  if     (libis_func_is(f,"pow")) { libis_func_aset(g,0,FR(libis_func_aget(f,0))); libis_func_aset(g,1,FR(libis_func_aget(f,1))); }
  else if(libis_func_has_power(f)){ libis_func_aset(g,0,libis_func_clone(FR(f))); libis_func_set_power(libis_func_aget(g,0),1); libis_func_aset(g,1,libis_func_bigint_int(libis_func_power(f),1)); }
  else                      { libis_func_aset(g,0,FR(f)); libis_func_aset(g,1,libis_func_one()); }
  f=libis_func_del(f);
  return g;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Combine equal bases by adding their exponents.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_mul_args_pow(f);
 @endcode
 @see libis_func_is_mul(), libis_func_asize(), libis_func_mul_split_pow_list(), libis_func_aget(), libis_func_aset()
 @else
 @brief 底が等しい因子の指数を加えてまとめる。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_mul_args_pow(f);
 @endcode
 @see libis_func_is_mul(), libis_func_asize(), libis_func_mul_split_pow_list(), libis_func_aget(), libis_func_aset()
 @endif
 */
void libis_func_mul_args_pow(func_t *f)
{
  int i,j;
  func_t *g=NULL;
  if(!libis_func_is_mul(f)){ FUNC_ERROR_ARG1("libis_func_mul_args_pow",f); }
  // convert args to split list
  for(i=0; i<libis_func_asize(f); i++){
    g=libis_func_mul_split_pow_list(FR(libis_func_aget(f,i)));
    libis_func_aset(f,i,FR(g));
    g=libis_func_del(g);
  }
  // add a arg to same arg
  for(i=0; i<libis_func_asize(f); i++){
    for(j=i+1; libis_func_aget(f,i)!=NULL && j<libis_func_asize(f); j++){
      if(libis_func_aget(f,j)!=NULL && libis_func_cmp(libis_func_aget(libis_func_aget(f,i),0),libis_func_aget(libis_func_aget(f,j),0))==0){
	g=libis_func_list(2);
	libis_func_aset(g,0,FR(libis_func_aget(libis_func_aget(f,i),0)));
	libis_func_aset(g,1,libis_func_add(FR(libis_func_aget(libis_func_aget(f,i),1)),FR(libis_func_aget(libis_func_aget(f,j),1))));
	libis_func_aset(f,i,FR(g));
	libis_func_adel(f,j);
	g=libis_func_del(g);
      }
    }
  }
  // convert list to pow
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_aget(f,i)!=NULL){
      g=libis_func_pow(FR(libis_func_aget(libis_func_aget(f,i),0)),FR(libis_func_aget(libis_func_aget(f,i),1)));
      libis_func_aset(f,i,FR(g));
      g=libis_func_del(g);
    }
  }
  libis_func_a_rm_null(f);
}


////////////////////////////////////////////////////

/**
 @if en
 @brief Return the product of factors matching fis followed by the product of the other factors.
 @param[in] f Transfer one owned reference.
 @param[in] fis Predicate callback.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mul_split_list(f, fis);
 @endcode
 @see libis_func_list(), libis_func_is_mul(), libis_func_power(), libis_func_flatten(), libis_func_aset()
 @else
 @brief fis に該当する因子の積と残りの因子の積をこの順にリストで返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] fis 判定用関数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mul_split_list(f, fis);
 @endcode
 @see libis_func_list(), libis_func_is_mul(), libis_func_power(), libis_func_flatten(), libis_func_aset()
 @endif
 */
func_t *libis_func_mul_split_list(func_t *f, func_is_t *fis)
{
  int i;
  func_t *g=NULL;
  if(f==NULL){ FUNC_ERROR_ARG1("libis_func_mul_split_list",f); }
  g=libis_func_list(2);
  if(libis_func_is_mul(f) && libis_func_power(f)==1){
    f=libis_func_flatten(f,__func_mul);
    libis_func_aset(g,0,libis_func_clone(FR(f)));
    libis_func_aset(g,1,libis_func_clone(FR(f)));
    for(i=0; i<libis_func_asize(f); i++){
      if(fis(libis_func_aget(f,i))){ libis_func_adel(libis_func_aget(g,1),i); }
      else                   { libis_func_adel(libis_func_aget(g,0),i); }
    }
    libis_func_aset(g,0,libis_func_mul_eval_size(FR(libis_func_aget(g,0))));
    libis_func_aset(g,1,libis_func_mul_eval_size(FR(libis_func_aget(g,1))));
  }else if(fis(f)){
    libis_func_aset(g,0,FR(f));
    libis_func_aset(g,1,libis_func_one());
  }else{
    libis_func_aset(g,0,libis_func_one());
    libis_func_aset(g,1,FR(f));
  }
  f=libis_func_del(f);
  return g;
}


///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Combine factors selected by fis and fin by multiplication.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @param[in] fin Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_mul_args(f, fis, fin);
 @endcode
 @see libis_func_is_mul(), libis_func_asize(), libis_func_aget(), libis_func_aset(), libis_func_mul()
 @else
 @brief fis と fin が選ぶ因子を掛け合わせてまとめる。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @param[in] fin 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_mul_args(f, fis, fin);
 @endcode
 @see libis_func_is_mul(), libis_func_asize(), libis_func_aget(), libis_func_aset(), libis_func_mul()
 @endif
 */
void libis_func_mul_args(func_t *f, func_is_t *fis, func_is_t *fin)
{
  int i,j;
  if(!libis_func_is_mul(f)){ FUNC_ERROR_ARG1("libis_func_mul_args",f); }
  for(i=0; i<libis_func_asize(f); i++){
    for(j=0; fis(libis_func_aget(f,i)) && j<libis_func_asize(f); j++){
      if(i!=j && fin(libis_func_aget(f,j))){
        libis_func_aset(f,i,libis_func_mul(FR(libis_func_aget(f,i)),FR(libis_func_aget(f,j))));
	libis_func_adel(f,j);
      }
    }
  }
  libis_func_a_rm_null(f);
}

///private/////////////////////////////////////////////////////////

/**
 @if en
 @brief Remove empty slots and simplify products with zero or one factor.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mul_eval_size(f);
 @endcode
 @see libis_func_is_mul(), libis_func_a_rm_null(), libis_func_args_sort(), libis_func_asize(), libis_func_del()
 @else
 @brief 空き位置を除き、因子が零個または一個の積を簡約する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mul_eval_size(f);
 @endcode
 @see libis_func_is_mul(), libis_func_a_rm_null(), libis_func_args_sort(), libis_func_asize(), libis_func_del()
 @endif
 */
func_t *libis_func_mul_eval_size(func_t *f)
{
  func_t *g;
  if(!libis_func_is_mul(f)){ FUNC_ERROR_ARG1("libis_func_mul_eval_size",f); }
  libis_func_a_rm_null(f);
  libis_func_args_sort(f);
  if     (libis_func_asize(f)<=0){ f=libis_func_del(f); return libis_func_one(); }
  else if(libis_func_asize(f)==1){ g=libis_func_pow(FR(libis_func_aget(f,0)),libis_func_bigint_int(libis_func_power(f),1)); f=libis_func_del(f); return g; }
  else                     { return f; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Combine factors and apply the stored exponent to a zero product. Return non-product inputs unchanged.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_mul_eval(f);
 @endcode
 @see libis_func_is_mul(), libis_func_flatten(), libis_func_mul_args(), libis_func_mul_args_pow(), libis_func_a_rm_op()
 @else
 @brief 因子をまとめ、積が零の場合も格納済みの指数を適用する。積以外の入力はそのまま返す。
 @param[in] f 所有する参照を 1 つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_mul_eval(f);
 @endcode
 @see libis_func_is_mul(), libis_func_flatten(), libis_func_mul_args(), libis_func_mul_args_pow(), libis_func_a_rm_op()
 @endif
 */
func_t *libis_func_mul_eval(func_t *f)
{
  if(!libis_func_is_mul(f)) return f;
  f=libis_func_flatten(f,__func_mul);
  libis_func_mul_args(f,libis_func_is_complex,libis_func_is_number);
  libis_func_mul_args(f,libis_func_is_real,libis_func_is_number);
  libis_func_mul_args(f,libis_func_in_bigint,libis_func_in_bigint);
  libis_func_mul_args(f,libis_func_is_var,libis_func_is_var);
  libis_func_mul_args_pow(f);
  if(libis_func_a_has_op(f,libis_func_is_zero)){
    int exponent=libis_func_power(f);
    libis_func_del(f);
    return libis_func_pow_n(libis_func_zero(),exponent);
  }
  libis_func_a_rm_op(f,libis_func_is_one);
  f=libis_func_mul_split(f);
  return libis_func_mul_eval_size(f);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for a product of exponent one with a numeric first factor and a separated nonnumeric second factor.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_split_mul(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_asize(), libis_func_is_number(), libis_func_aget()
 @else
 @brief 指数 1 の二因子の積で、第 1 因子が数値、第 2 因子が係数を分離した非数値部分かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_split_mul(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_asize(), libis_func_is_number(), libis_func_aget()
 @endif
 */
int libis_func_is_split_mul(func_t *f)
{
  if(libis_func_is_mul(f) && libis_func_power(f)==1 &&
     libis_func_asize(f)==2 &&
     libis_func_is_number(libis_func_aget(f,0)) &&
     libis_func_is_split(libis_func_aget(f,1))){ return 1; }
  else { return 0; }
}

/**
 @if en
 @brief Test for a nonnumeric expression excluding NULL and products of exponent one containing a numeric factor.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_split(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mul(), libis_func_power(), libis_func_asize(), libis_func_aget()
 @else
 @brief NULL と、数値因子を含む指数 1 の積を除き、数値でない式かどうかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_split(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mul(), libis_func_power(), libis_func_asize(), libis_func_aget()
 @endif
 */
int libis_func_is_split(func_t *f)
{
  int i;
  if     (f==NULL)          { return 0; }
  else if(libis_func_is_number(f)){ return 0; }
  else if(!(libis_func_is_mul(f) && libis_func_power(f)==1)){ return 1; }
  // mul^1
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_is_number(libis_func_aget(f,i))){ return 0; }
  }
  return 1;
}

/**
 @if en
 @brief Borrow the numeric factor of a separated product or the number itself.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_get_number_part(f);
 @endcode
 @see libis_func_is_split_mul(), libis_func_is_number(), libis_func_is_split()
 @else
 @brief 分離済みの積の数値係数、または数値自体を借用する。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_get_number_part(f);
 @endcode
 @see libis_func_is_split_mul(), libis_func_is_number(), libis_func_is_split()
 @endif
 */
func_t *libis_func_get_number_part(func_t *f)
{
  if     (f==NULL)             { return NULL; }
  else if(libis_func_is_split_mul(f)){ return libis_func_aget(f,0); }
  else if(libis_func_is_number(f))   { return f; }
  else if(libis_func_is_split(f))    { return NULL; }
  else                         { return NULL; }
}

/**
 @if en
 @brief Borrow the nonnumeric part of a separated expression.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_get_split_part(f);
 @endcode
 @see libis_func_is_split_mul(), libis_func_is_number(), libis_func_is_split()
 @else
 @brief 分離済みの式の数値係数以外の部分を借用する。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_get_split_part(f);
 @endcode
 @see libis_func_is_split_mul(), libis_func_is_number(), libis_func_is_split()
 @endif
 */
func_t *libis_func_get_split_part(func_t *f)
{
  if     (f==NULL)             { return NULL; }
  else if(libis_func_is_split_mul(f)){ return libis_func_aget(f,1); }
  else if(libis_func_is_number(f))   { return NULL; }
  else if(libis_func_is_split(f))    { return f; }
  else                         { return NULL; }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Separate the numeric coefficient from the other factors of a product.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_mul_split(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_is_number(), libis_func_is_split(), libis_func_is_split_mul()
 @else
 @brief 積の数値係数をほかの因子から分離する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_mul_split(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_is_number(), libis_func_is_split(), libis_func_is_split_mul()
 @endif
 */
func_t *libis_func_mul_split(func_t *f)
{
  func_t *g=NULL,*h=NULL;
  if(!(libis_func_is_mul(f) && libis_func_power(f)==1)){ return f; }
  if(libis_func_is_number(f))                    { return f; }
  if(libis_func_is_split(f))                     { return f; }
  if(libis_func_is_split_mul(f))                 { return f; }
  h=libis_func_mul_split_list(FR(f),libis_func_is_number);
  g=libis_func_mul(FR(libis_func_aget(h,0)),FR(libis_func_aget(h,1)));
  f=libis_func_del(f);
  h=libis_func_del(h);
  return g;
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 * f2` (mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_mul(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_is_one(), libis_func_is_var(), libis_func_in_bigint()
 @else
 @brief `f1 * f2` を計算（積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_mul(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_is_one(), libis_func_is_var(), libis_func_in_bigint()
 @endif
 */
func_t *libis_func_mul(func_t *f1, func_t *f2)
{
  if     (f1==NULL || f2==NULL)                      { FUNC_ERROR_ARG2("libis_func_mul",f1,f2); }
  else if(libis_func_is_zero(f1))                          { f1=libis_func_del(f1); f2=libis_func_del(f2); return libis_func_zero(); }
  else if(libis_func_is_zero(f2))                          { f1=libis_func_del(f1); f2=libis_func_del(f2); return libis_func_zero(); }
  else if(libis_func_is_one(f1))                           { f1=libis_func_del(f1); return f2; }
  else if(libis_func_is_one(f2))                           { f2=libis_func_del(f2); return f1; }
  else if(libis_func_is_var(f1)     && libis_func_is_var(f2))    { return libis_func_var_mul(f1,f2); }
  else if(libis_func_in_bigint(f1)  && libis_func_in_bigint(f2)) { return libis_func_bigint_mul(f1,f2); }
  else if(libis_func_in_real(f1)    && libis_func_in_real(f2))   { return libis_func_real_mul(f1,f2); }
  else if(libis_func_in_complex(f1) && libis_func_in_complex(f2)){ return libis_func_complex_mul(f1,f2); }
  else if(libis_func_is_real(f1)    && libis_func_is_number(f2)) { return libis_func_mul(f1,libis_func_evalf(f2)); }
  else if(libis_func_is_complex(f1) && libis_func_is_number(f2)) { return libis_func_mul(f1,libis_func_evalf(f2)); }
  else if(libis_func_is_number(f1)  && libis_func_is_real(f2))   { return libis_func_mul(libis_func_evalf(f1),f2); }
  else if(libis_func_is_number(f1)  && libis_func_is_complex(f2)){ return libis_func_mul(libis_func_evalf(f1),f2); }
  else if(libis_func_is_number(f1)  && libis_func_is_split(f2))  { return libis_func_arg2_new(__func_mul,f1,f2); }
  else if(libis_func_is_number(f2)  && libis_func_is_split(f1))  { return libis_func_arg2_new(__func_mul,f2,f1); }
  else                                               { return libis_func_mul_eval(libis_func_arg2_new(__func_mul,f1,f2)); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Raise a product to the integer power pow.
 @param[in] f Transfer one owned reference.
 @param[in] pow Integer exponent. A combined stored exponent outside the int range triggers LIBIS_FAIL.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mul_pow_n(f, pow);
 @endcode
 @see libis_func_one(), libis_func_is_split_mul(), libis_func_get_number_part(), libis_func_pow_n(), libis_func_get_split_part()
 @else
 @brief 積を整数 pow 乗する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] pow 整数の指数。合成して格納する指数が int の範囲を超える場合は LIBIS_FAIL を呼ぶ。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mul_pow_n(f, pow);
 @endcode
 @see libis_func_one(), libis_func_is_split_mul(), libis_func_get_number_part(), libis_func_pow_n(), libis_func_get_split_part()
 @endif
 */
func_t *libis_func_mul_pow_n(func_t *f, int pow)
{
  func_t *g=NULL,*c=NULL,*x=NULL;
  if(f!=NULL && pow==0){ g=libis_func_one(); }
  else if(libis_func_is_split_mul(f)){
    c=libis_func_get_number_part(f);
    if(c==NULL){ c=libis_func_one(); }else{ c=FR(c); }
    c=libis_func_pow_n(c,pow);
    x=libis_func_pow_n(FR(libis_func_get_split_part(f)),pow);
    g=libis_func_mul(FR(c),FR(x));
  }else if(libis_func_is_mul(f)){
    g=libis_func_clone(FR(f));
    long long exponent=(long long)libis_func_power(g)*pow;
    if(exponent<INT_MIN || exponent>INT_MAX) LIBIS_FAIL();
    libis_func_set_power(g,(int)exponent);
  }else{ FUNC_ERROR_ARG1("libis_func_mul_pow_n",f); }
  c=libis_func_del(c);
  x=libis_func_del(x);
  f=libis_func_del(f);
  return g;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Construct a product with n argument slots.
 @param[in] n Initial number of empty argument slots.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_mul_new(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 引数を n 個格納できる積の式を生成する。
 @param[in] n 空の引数格納位置の初期個数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_mul_new(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_mul_new(int n)
{
  func_t *f=NULL;
  f=libis_func_new(__func_mul);
  libis_func_a_resize(f,n);
  return f;
}


//EOF
