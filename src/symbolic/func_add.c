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

#define FR(F) (libis_func_retain(F))
#define FGET_SP(f) (libis_func_get_split_part(f))
#define FGET_NB(f) (libis_func_get_number_part(f))

//////////////////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse add syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_add_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 和の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_add_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_add_script(func_t *f)
{
  int i;
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"%+",BLK0,BLK1)){
      a=libis_strings_split(libis_func_strings_at(f,0),"+",BLK0,BLK1,SPC);
      if(libis_strings_size(a)>0){
	g=libis_func_add_new(libis_strings_size(a));
	for(i=0; i<libis_func_asize(g); i++){
	  libis_func_aset(g,i,libis_func_script(libis_strings_at(a,i)));
	}
	g=libis_func_add_eval(g);
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}


/////////////////////////////////////

static char *__func_add="add";

/////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for add.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_ADD`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = libis_func_add_eval`, `print = libis_func_add_print`.
 @code{.c}
 func_t * result = libis_func_op_add_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief add の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_ADD`, `amax = FUNC_NOLIMIT`, `type = FUNC_SCALAR_DEPEND`, `ptype = FUNC_P_POWER`, `eval = libis_func_add_eval`, `print = libis_func_add_print`。
 @code{.c}
 func_t * result = libis_func_op_add_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_add_new(void)
{
  func_t *f=libis_func_builtin_new(__func_add);
  libis_func_builtin_p(f)->order=FUNC_ORDER_ADD;
  libis_func_builtin_p(f)->amax=FUNC_NOLIMIT;
  libis_func_builtin_p(f)->type=FUNC_SCALAR_DEPEND;
  libis_func_builtin_p(f)->ptype=FUNC_P_POWER;
  libis_func_builtin_p(f)->p_new=libis_func_pow_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_pow_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_pow_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_power_cmp;
  libis_func_builtin_p(f)->eval=libis_func_add_eval;
  libis_func_builtin_p(f)->print=libis_func_add_print;
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Print the add representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_add_print(f);
 @endcode
 @see libis_func_power(), libis_func_asize(), libis_func_is_bigint(), libis_func_aget(), libis_func_bigint_sgn()
 @else
 @brief 和を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_add_print(f);
 @endcode
 @see libis_func_power(), libis_func_asize(), libis_func_is_bigint(), libis_func_aget(), libis_func_bigint_sgn()
 @endif
 */
void libis_func_add_print(func_t *f)
{
  int i;
  if(libis_func_power(f)!=1) printf("(");
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_is_bigint(libis_func_aget(f,i)) && libis_func_bigint_sgn(libis_func_aget(f,i))<0){ } // do nothing
    else if(libis_func_is_mul(libis_func_aget(f,i)) && libis_func_asize(libis_func_aget(f,i))>0 && libis_func_is_bigint(libis_func_aget(f,i)->a[0]) && libis_func_bigint_sgn(libis_func_aget(f,i)->a[0])<0){ } // do nothing
    else if(i>=1){ printf("+"); }
    if(libis_func_is_add(libis_func_aget(f,i)) && libis_func_power(libis_func_aget(f,i))==1){ printf("("); }
    libis_func_print(libis_func_aget(f,i));
    if(libis_func_is_add(libis_func_aget(f,i)) && libis_func_power(libis_func_aget(f,i))==1){ printf(")"); }
  }
  if(libis_func_power(f)!=1) printf(")");
  libis_func_print_hat(libis_func_power(f));
}


/////////////////////////////////////

/**
 @if en
 @brief Test for add.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_add(f);
 @endcode
 @see func_add.c
 @else
 @brief 和かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_add(f);
 @endcode
 @see func_add.c
 @endif
 */
int libis_func_is_add(func_t *f)
{
  return libis_func_is(f,__func_add);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Collect terms with equal factors after separating coefficients selected by fis.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_add_args_collect(f, fis);
 @endcode
 @see libis_func_is_add(), libis_func_asize(), libis_func_mul_split_list(), libis_func_aget(), libis_func_aset()
 @else
 @brief fis が選ぶ係数を分離し、残りの因子が等しい項をまとめる。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_add_args_collect(f, fis);
 @endcode
 @see libis_func_is_add(), libis_func_asize(), libis_func_mul_split_list(), libis_func_aget(), libis_func_aset()
 @endif
 */
void libis_func_add_args_collect(func_t *f, func_is_t *fis)
{
  int i,j;
  func_t *g=NULL;
  if(!libis_func_is_add(f)){ FUNC_ERROR_ARG1("libis_func_add_args_collect",f); }
  // convert args to split list
  for(i=0; i<libis_func_asize(f); i++){
    g=libis_func_mul_split_list(FR(libis_func_aget(f,i)),fis);
    libis_func_aset(f,i,FR(g));
    g=libis_func_del(g);
  }
  // add a arg to same arg
  for(i=0; i<libis_func_asize(f); i++){
    for(j=i+1; libis_func_aget(f,i)!=NULL && !libis_func_is_one(libis_func_aget(libis_func_aget(f,i),1)) && j<libis_func_asize(f); j++){
      if(libis_func_aget(f,j)!=NULL && libis_func_cmp(libis_func_aget(libis_func_aget(f,i),1),libis_func_aget(libis_func_aget(f,j),1))==0){
	g=libis_func_list(2);
	libis_func_aset(g,0,libis_func_add(FR(libis_func_aget(libis_func_aget(f,i),0)),FR(libis_func_aget(libis_func_aget(f,j),0))));
	libis_func_aset(g,1,FR(libis_func_aget(libis_func_aget(f,i),1)));
	libis_func_aset(f,i,FR(g));
	libis_func_adel(f,j);
	g=libis_func_del(g);
      }
    }
  }
  // convert list to mul
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_aget(f,i)!=NULL){
      g=libis_func_mul(FR(libis_func_aget(libis_func_aget(f,i),0)),FR(libis_func_aget(libis_func_aget(f,i),1)));
      libis_func_aset(f,i,FR(g));
      g=libis_func_del(g);
    }
  }
  libis_func_a_rm_null(f);
}

////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Combine terms selected by fis with those selected by fin by addition.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @param[in] fin Predicate callback.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_add_args(f, fis, fin);
 @endcode
 @see libis_func_is_add(), libis_func_asize(), libis_func_aget(), libis_func_aset(), libis_func_add()
 @else
 @brief fis が選ぶ項に fin が選ぶほかの項を加えてまとめる。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @param[in] fin 判定用関数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_add_args(f, fis, fin);
 @endcode
 @see libis_func_is_add(), libis_func_asize(), libis_func_aget(), libis_func_aset(), libis_func_add()
 @endif
 */
void libis_func_add_args(func_t *f, func_is_t *fis, func_is_t *fin)
{
  int i,j;
  if(!libis_func_is_add(f)){ FUNC_ERROR_ARG1("libis_func_add_args",f); }
  for(i=0; i<libis_func_asize(f); i++){
    for(j=0; fis(libis_func_aget(f,i)) && j<libis_func_asize(f); j++){
      if(i!=j && fin(libis_func_aget(f,j))){
        libis_func_aset(f,i,libis_func_add(FR(libis_func_aget(f,i)),FR(libis_func_aget(f,j))));
	libis_func_adel(f,j);
      }
    }
  }
  libis_func_a_rm_null(f);
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Collect like terms and apply the stored power even when the sum reduces to zero.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_add_eval(f);
 @endcode
 @see libis_func_is_add(), libis_func_flatten(), libis_func_add_args(), libis_func_add_args_collect(), libis_func_a_rm_op()
 @else
 @brief 同類項をまとめ、和が 0 に簡約された場合も格納済みの指数を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_add_eval(f);
 @endcode
 @see libis_func_is_add(), libis_func_flatten(), libis_func_add_args(), libis_func_add_args_collect(), libis_func_a_rm_op()
 @endif
 */
func_t *libis_func_add_eval(func_t *f)
{
  func_t *g;
  if(!libis_func_is_add(f)){ FUNC_ERROR_ARG1("libis_func_add_eval",f); }
  f=libis_func_flatten(f,__func_add);
  libis_func_add_args(f,libis_func_is_complex,libis_func_is_number);
  libis_func_add_args(f,libis_func_is_real,libis_func_is_number);
  libis_func_add_args(f,libis_func_in_bigint,libis_func_in_bigint);
  libis_func_add_args_collect(f,libis_func_in_complex);
  libis_func_add_args_collect(f,libis_func_is_number);
  libis_func_a_rm_op(f,libis_func_is_zero);
  libis_func_args_sort(f);
  libis_func_args_reverse(f);
  if(libis_func_asize(f)<=0){
    int exponent=libis_func_power(f);
    libis_func_del(f);
    return libis_func_pow_n(libis_func_zero(),exponent);
  }
  else if(libis_func_asize(f)==1){ g=libis_func_pow(FR(libis_func_aget(f,0)),libis_func_bigint_int(libis_func_power(f),1)); f=libis_func_del(f); return g; }
  else                     { return f; }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate `f1 + f2` (add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_add(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex()
 @else
 @brief `f1 + f2` を計算（和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_add(f1, f2);
 @endcode
 @see libis_func_is_zero(), libis_func_del(), libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex()
 @endif
 */
func_t *libis_func_add(func_t *f1, func_t *f2)
{
  if     (f1==NULL || f2==NULL)                      { FUNC_ERROR_ARG2("libis_func_add",f1,f2); }
  else if(libis_func_is_zero(f1))                          { f1=libis_func_del(f1); return f2; }
  else if(libis_func_is_zero(f2))                          { f2=libis_func_del(f2); return f1; }
  else if(libis_func_in_bigint(f1)  && libis_func_in_bigint(f2)) { return libis_func_bigint_add(f1,f2); }
  else if(libis_func_in_real(f1)    && libis_func_in_real(f2))   { return libis_func_real_add(f1,f2); }
  else if(libis_func_in_complex(f1) && libis_func_in_complex(f2)){ return libis_func_complex_add(f1,f2); }
  else if(libis_func_is_real(f1)    && libis_func_is_number(f2)) { return libis_func_add(f1,libis_func_evalf(f2)); }
  else if(libis_func_is_complex(f1) && libis_func_is_number(f2)) { return libis_func_add(f1,libis_func_evalf(f2)); }
  else if(libis_func_is_number(f1)  && libis_func_is_real(f2))   { return libis_func_add(libis_func_evalf(f1),f2); }
  else if(libis_func_is_number(f1)  && libis_func_is_complex(f2)){ return libis_func_add(libis_func_evalf(f1),f2); }
  else if(libis_func_in_vec(f1)     && libis_func_in_vec(f2))    { return libis_func_vec_add(f1,f2); }
  else if(libis_func_in_mat(f1)     && libis_func_in_mat(f2))    { return libis_func_mat_add(f1,f2); }
  else                                               { return libis_func_add_eval(libis_func_arg2_new(__func_add,f1,f2)); }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Construct a sum with n argument slots.
 @param[in] n Initial number of empty argument slots.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_add_new(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 引数を n 個格納できる和の式を生成する。
 @param[in] n 空の引数格納位置の初期個数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_add_new(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_add_new(int n)
{
  func_t *f=NULL;
  f=libis_func_new(__func_add);
  libis_func_a_resize(f,n);
  return f;
}


//EOF
