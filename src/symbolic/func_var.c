/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include <errno.h>
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) libis_func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

static int variable_integer(const char *token,int *value)
{
  char *end;
  if(!token) return 0;
  errno=0;
  long v=strtol(token,&end,10);
  if(end==token || *end || errno==ERANGE || v<INT_MIN || v>INT_MAX) return 0;
  *value=(int)v;
  return 1;
}

/**
 @if en
 @brief Parse var syntax.
 @param[in] f Transfer one owned reference.
 @return Parsed variable power, or the unchanged input for unrecognized syntax or integers outside the int range.
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_var_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @else
 @brief 変数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 解析した変数のべき。構文が一致しない場合と整数が int の範囲外の場合は元の入力。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_var_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split()
 @endif
 */
func_t *libis_func_var_script(func_t *f)
{
  strings *a=NULL;
  int index,exponent;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^#%d+$",NULL,NULL)){ // variable
      a=libis_strings_split(libis_func_strings_at(f,0),"#",NULL,NULL,SPC);
      if(libis_strings_size(a)==1){
	if(variable_integer(libis_strings_at(a,0),&index)) g=libis_func_var1(index,1);
      }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^#%d+%^%d+$",NULL,NULL)){ // variable with power
      a=libis_strings_split(libis_func_strings_at(f,0),"#^",NULL,NULL,SPC);
      if(libis_strings_size(a)==2){
	if(variable_integer(libis_strings_at(a,0),&index) && variable_integer(libis_strings_at(a,1),&exponent)){
          g=libis_func_var1(index,exponent);
        }
      }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^#%d+%^(%p?%d+)$",NULL,NULL)){ // variable with power
      a=libis_strings_split(libis_func_strings_at(f,0),"#^()",NULL,NULL,SPC);
      if(libis_strings_size(a)==2){
	if(variable_integer(libis_strings_at(a,0),&index) && variable_integer(libis_strings_at(a,1),&exponent)){
          g=libis_func_var1(index,exponent);
        }
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  return g;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Print the var representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_var_print(f);
 @endcode
 @see libis_func_scope_vlist(), libis_func_var_size(), libis_func_var_num(), libis_func_strings_size(), libis_func_strings_at()
 @else
 @brief 変数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_var_print(f);
 @endcode
 @see libis_func_scope_vlist(), libis_func_var_size(), libis_func_var_num(), libis_func_strings_size(), libis_func_strings_at()
 @endif
 */
void libis_func_var_print(func_t *f)
{
  func_t *vars=NULL;
  int i;
  vars=libis_func_scope_vlist(0);
  for(i=0; i<libis_func_var_size(f); i++){
    if(vars!=NULL && libis_func_var_num(f,i)>=0 && libis_func_var_num(f,i)<(libis_func_strings_size(vars))){
      printf("%s",libis_func_strings_at(vars,libis_func_var_num(f,i)));
    }else{
      printf("#%d",libis_func_var_num(f,i));
    }
    libis_func_print_hat(libis_func_var_pow(f,i));
    if(i<libis_func_var_size(f)-1) printf("*");
  }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the variable payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_var_p_new(f);
 @endcode
 @see libis_func_var_p_del()
 @else
 @brief f の変数データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_var_p_new(f);
 @endcode
 @see libis_func_var_p_del()
 @endif
 */
void libis_func_var_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ libis_func_var_p_del(f); }
  f->ptype=FUNC_P_VAR;
  f->p.mem=malloc(sizeof(func_var_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.var->n=0;
  f->p.var->num=NULL;
  f->p.var->pow=NULL;
}

/**
 @if en
 @brief Release the variable payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_ivec_free()
 @else
 @brief f の変数データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_ivec_free()
 @endif
 */
void libis_func_var_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("libis_func_var_p_del",f); }
  if(f->p.var!=NULL){
    f->p.var->num=libis_ivec_free(f->p.var->num);
    f->p.var->pow=libis_ivec_free(f->p.var->pow);
    free(f->p.var);
    f->p.var=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the variable payload from g to f.
 @param[in,out] f Destination with an empty or variable payload. Self-copy leaves it unchanged.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_var_p_del(), libis_ivec_allocate(), libis_ivec_copy()
 @else
 @brief g の変数データを f に複製する。
 @param[in,out] f データが空または変数型の複製先。自己複製では変更しない。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_var_p_del(), libis_ivec_allocate(), libis_ivec_copy()
 @endif
 */
void libis_func_var_p_clone(func_t *f, func_t *g)
{
  int n;
  if(libis_func_ptype(g)!=FUNC_P_VAR){ FUNC_ERROR_ARG2("libis_func_var_p_clone",f,g); }
  if(f==g) return;
  if(f->p.mem!=NULL){ libis_func_var_p_del(f); }
  f->ptype=FUNC_P_VAR;
  f->p.mem=malloc(sizeof(func_var_struct));
  if(!f->p.mem) LIBIS_FAIL();
  n=g->p.var->n;
  f->p.var->n=n;
  f->p.var->num=libis_ivec_allocate(n);
  f->p.var->pow=libis_ivec_allocate(n);
  libis_ivec_copy(n,f->p.var->num,g->p.var->num);
  libis_ivec_copy(n,f->p.var->pow,g->p.var->pow);
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Resize the variable payload of f.
 @param[in,out] f Expression to update.
 @param[in] n New number of pairs. A nonnegative size discards all previous pairs.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_var_p_new(), libis_ivec_free(), libis_ivec_allocate()
 @else
 @brief f の変数データの大きさを変更する。
 @param[in,out] f 更新対象の式。
 @param[in] n 新しい組数。非負の値で既存の組をすべて破棄する。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_var_p_new(), libis_ivec_free(), libis_ivec_allocate()
 @endif
 */
void libis_func_var_p_resize(func_t *f, int n)
{
  if(libis_func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("libis_func_var_p_resize",f); }
  if(f->p.var==NULL){ libis_func_var_p_new(f); }
  if(n>=0){
    f->p.var->num=libis_ivec_free(f->p.var->num);
    f->p.var->pow=libis_ivec_free(f->p.var->pow);
    f->p.var->n=n;
    f->p.var->num=libis_ivec_allocate(n);
    f->p.var->pow=libis_ivec_allocate(n);
  }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Return the length of the variable.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_size(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 変数の要素数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_size(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_var_size(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("libis_func_var_size",f); }
  return f->p.var->n;
}

/**
 @if en
 @brief Return the variable number at index i.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_num(f, i);
 @endcode
 @see libis_func_ptype(), libis_func_var_size()
 @else
 @brief 位置 i の変数番号を返す。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_num(f, i);
 @endcode
 @see libis_func_ptype(), libis_func_var_size()
 @endif
 */
int libis_func_var_num(func_t *f, int i)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_VAR || f->p.var==NULL || f->p.var->num==NULL || i<0 || i>=libis_func_var_size(f)){ FUNC_ERROR_ARG1("libis_func_var_num",f); }
  return f->p.var->num[i];
}

/**
 @if en
 @brief Return the exponent at index i.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_pow(f, i);
 @endcode
 @see libis_func_ptype(), libis_func_var_size()
 @else
 @brief 位置 i の指数を返す。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_pow(f, i);
 @endcode
 @see libis_func_ptype(), libis_func_var_size()
 @endif
 */
int libis_func_var_pow(func_t *f, int i)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_VAR || f->p.var==NULL || f->p.var->pow==NULL || i<0 || i>=libis_func_var_size(f)){ FUNC_ERROR_ARG1("libis_func_var_pow",f); }
  return f->p.var->pow[i];
}

/////////////////////////////////////////////////////

static char *__func_var="@#";

/**
 @if en
 @brief Allocate space for n variable and exponent pairs.
 @param[in] n Number of variable and exponent pairs.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_var(n);
 @endcode
 @see libis_func_new(), libis_func_var_p_resize()
 @else
 @brief 変数番号と指数の組を n 個格納する式を作る。
 @param[in] n 変数番号と指数の組数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_var(n);
 @endcode
 @see libis_func_new(), libis_func_var_p_resize()
 @endif
 */
func_t *libis_func_var(int n)
{
  func_t *f=NULL;
  f=libis_func_new(__func_var);
  libis_func_var_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Form variable var raised to pow, simplifying exponent zero to one.
 @param[in] var Nonnegative variable index.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_var1(var, pow);
 @endcode
 @see libis_func_var()
 @else
 @brief 番号 var の変数の pow 乗を作り、指数ゼロなら定数1に簡約。
 @param[in] var 非負の変数番号。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_var1(var, pow);
 @endcode
 @see libis_func_var()
 @endif
 */
func_t *libis_func_var1(int var, int pow)
{
  func_t *f=NULL;
  if(pow==0) return libis_func_one();
  if(var>=0){
    f=libis_func_var(1);
    f->p.var->num[0]=var;
    f->p.var->pow[0]=pow;
  }
  return f;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Test for var.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_var(f);
 @endcode
 @see func_var.c
 @else
 @brief 変数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_var(f);
 @endcode
 @see func_var.c
 @endif
 */
int libis_func_is_var(func_t *f)
{
  return libis_func_is(f,__func_var);
}

/**
 @if en
 @brief Test for a single variable raised to the first power.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_1var(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var_pow()
 @else
 @brief 変数が一つで指数が 1 かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_1var(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var_pow()
 @endif
 */
int libis_func_is_1var(func_t *f)
{
  return (f!=NULL && libis_func_is_var(f) && libis_func_var_size(f)==1 && libis_func_var_pow(f,0)==1);
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for var.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_VAR`, `ptype = FUNC_P_VAR`, `print = libis_func_var_print`.
 @code{.c}
 func_t * result = libis_func_op_var_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief var の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_VAR`, `ptype = FUNC_P_VAR`, `print = libis_func_var_print`。
 @code{.c}
 func_t * result = libis_func_op_var_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_var_new(void)
{
  func_t *f=libis_func_builtin_new(__func_var);
  libis_func_builtin_p(f)->order=FUNC_ORDER_VAR;
  libis_func_builtin_p(f)->ptype=FUNC_P_VAR;
  libis_func_builtin_p(f)->p_new=libis_func_var_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_var_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_var_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_var_cmp;
  libis_func_builtin_p(f)->print=libis_func_var_print;
  return f;
}


//private///////////////////////////////////////////////////

/**
 @if en
 @brief Sort by variable number and permute exponents accordingly.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_sort(f);
 @endcode
 @see libis_func_is_var(), libis_ivec_allocate(), libis_func_var_size(), libis_ivec_sort(), libis_ivec_swap_index()
 @else
 @brief 変数番号順に整列し、指数も対応する順に並べ替える。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_sort(f);
 @endcode
 @see libis_func_is_var(), libis_ivec_allocate(), libis_func_var_size(), libis_ivec_sort(), libis_ivec_swap_index()
 @endif
 */
void libis_func_var_sort(func_t *f)
{
  int *I=NULL;
  if(libis_func_is_var(f)){
    I=libis_ivec_allocate(libis_func_var_size(f));
    libis_ivec_sort(libis_func_var_size(f),f->p.var->num,I);
    libis_ivec_swap_index(libis_func_var_size(f),f->p.var->pow,I);
    I=libis_ivec_free(I);
  }else{ FUNC_ERROR_ARG1("libis_func_var_sort",f); }
}


/**
 @if en
 @brief Combine equal variables by adding exponents, leaving zero exponents in vacated positions.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_mv_pow_mul(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 同じ変数の指数を加算し、統合元の指数を 0 にする。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_mv_pow_mul(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
void libis_func_var_mv_pow_mul(func_t *f)
{
  int i,j,flag;
  if(libis_func_is_var(f)){
    for(i=0; i<(libis_func_var_size(f))-1; i++){
      flag=1;
      if(f->p.var->pow[i]==0) flag=0;
      for(j=i+1; flag && j<libis_func_var_size(f); j++){
	if(f->p.var->num[i]==f->p.var->num[j]){
	  long long sum=(long long)f->p.var->pow[j]+f->p.var->pow[i];
          if(sum<INT_MIN || sum>INT_MAX) LIBIS_FAIL();
          f->p.var->pow[j]=(int)sum;
	  f->p.var->pow[i]=0;
	  flag=0;
	}
      }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_var_mv_pow_mul",f); }
}

/**
 @if en
 @brief Combine equal variables by taking the maximum exponent.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_mv_pow_lcm(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 同じ変数の指数の最大値を採用してまとめる。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_mv_pow_lcm(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
void libis_func_var_mv_pow_lcm(func_t *f)
{
  int i,j,flag;
  if(libis_func_is_var(f)){
    for(i=0; i<(libis_func_var_size(f))-1; i++){
      flag=1;
      for(j=i+1; flag && j<libis_func_var_size(f); j++){
	if(f->p.var->num[i]==f->p.var->num[j]){
	  if(f->p.var->pow[i] >= f->p.var->pow[j]){
	    f->p.var->pow[j]=f->p.var->pow[i];
	  }
	  f->p.var->pow[i]=0;
	  flag=0;
	}
      }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_var_mv_pow_lcm",f); }
}


/**
 @if en
 @brief For positive n, transfer the num and pow arrays to f.
 @param[in,out] f Expression to update.
 @param[in] n New pair count. A nonpositive count empties f without taking ownership of either input array.
 @param[in] num New array of variable indices.
 @param[in] pow New array of corresponding exponents.
 @details No return value.
 @code{.c}
 libis_func_var_replace(f, n, num, pow);
 @endcode
 @see libis_ivec_free()
 @else
 @brief n が正なら num と pow の配列を f に移す。
 @param[in,out] f 更新対象の式。
 @param[in] n 新しい組数。0 以下のときは入力配列を受け取らずに f を空にする。
 @param[in] num 新しい変数番号の配列。
 @param[in] pow 対応する新しい指数の配列。
 @details 戻り値なし。
 @code{.c}
 libis_func_var_replace(f, n, num, pow);
 @endcode
 @see libis_ivec_free()
 @endif
 */
void libis_func_var_replace(func_t *f, int n, int *num, int *pow)
{
  f->p.var->num=libis_ivec_free(f->p.var->num);
  f->p.var->pow=libis_ivec_free(f->p.var->pow);
  if(n<=0){
    f->p.var->n=0;
    f->p.var->num=NULL;
    f->p.var->pow=NULL;
  }else{
    f->p.var->n=n;
    f->p.var->num=num;
    f->p.var->pow=pow;
  }
}

/**
 @if en
 @brief Remove variables with exponent zero.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_var_rm_pow0(f);
 @endcode
 @see libis_func_is_var(), libis_ivec_allocate_index_if_not(), libis_func_var_size(), libis_func_var_replace(), libis_ivec_allocate()
 @else
 @brief 指数が 0 の変数を除く。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_var_rm_pow0(f);
 @endcode
 @see libis_func_is_var(), libis_ivec_allocate_index_if_not(), libis_func_var_size(), libis_func_var_replace(), libis_ivec_allocate()
 @endif
 */
void libis_func_var_rm_pow0(func_t *f)
{
  int n,*I=NULL,*pow=NULL,*num=NULL;
  if(libis_func_is_var(f)){
    I=libis_ivec_allocate_index_if_not(libis_func_var_size(f),f->p.var->pow,0,&n);
    if(n>=libis_func_var_size(f)){
      // do nothing
    }else if(n<=0){
      libis_func_var_replace(f,0,NULL,NULL);
    }else{
      num=libis_ivec_allocate(n);
      pow=libis_ivec_allocate(n);
      libis_ivec_copy_index(n,num,f->p.var->num,I);
      libis_ivec_copy_index(n,pow,f->p.var->pow,I);
      libis_func_var_replace(f,n,num,pow);
    }
    I=libis_ivec_free(I);
  }else{ FUNC_ERROR_ARG1("libis_func_var_rm_pow0",f); }
}

/**
 @if en
 @brief Normalize a product by summing exponents and removing zero powers.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_var_check_mul(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_sort(), libis_func_var_mv_pow_mul(), libis_func_var_rm_pow0(), libis_func_var_size()
 @else
 @brief 積の指数を加算し、指数が 0 の変数を除いて正規化する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_var_check_mul(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_sort(), libis_func_var_mv_pow_mul(), libis_func_var_rm_pow0(), libis_func_var_size()
 @endif
 */
func_t *libis_func_var_check_mul(func_t *f)
{
  if(libis_func_is_var(f)){
    libis_func_var_sort(f);
    libis_func_var_mv_pow_mul(f);
    libis_func_var_rm_pow0(f);
    if(libis_func_var_size(f)<=0){ f=libis_func_del(f); f=libis_func_one(); }
  }else{ FUNC_ERROR_ARG1("libis_func_var_check_mul",f); }
  return f;
}

/**
 @if en
 @brief Normalize the least common multiple by taking maximum exponents and dropping zero powers.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_var_check_lcm(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_sort(), libis_func_var_mv_pow_lcm(), libis_func_var_rm_pow0(), libis_func_var_size()
 @else
 @brief 指数の最大値を採用し、指数が 0 の変数を除いて最小公倍数を正規化する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_var_check_lcm(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_sort(), libis_func_var_mv_pow_lcm(), libis_func_var_rm_pow0(), libis_func_var_size()
 @endif
 */
func_t *libis_func_var_check_lcm(func_t *f)
{
  if(libis_func_is_var(f)){
    libis_func_var_sort(f);
    libis_func_var_mv_pow_lcm(f);
    libis_func_var_rm_pow0(f);
    if(libis_func_var_size(f)<=0){ f=libis_func_del(f); f=libis_func_one(); }
  }else{ FUNC_ERROR_ARG1("libis_func_var_check_lcm",f); }
  return f;
}

//////// private ////////////////

/**
 @if en
 @brief Evaluate `f1 * f2` (var mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_var_mul(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_mul()
 @else
 @brief `f1 * f2` を計算（変数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_var_mul(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_mul()
 @endif
 */
func_t *libis_func_var_mul(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(libis_func_is_var(f1) && libis_func_is_var(f2)){
    n=libis_func_var_size(f1);
    m=libis_func_var_size(f2);
    if(n>INT_MAX-m) LIBIS_FAIL();
    f=libis_func_var(n+m);
    libis_ivec_copy(n,f->p.var->num,f1->p.var->num);
    libis_ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    libis_ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    libis_ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    f=libis_func_var_check_mul(f);
  }else{ FUNC_ERROR_ARG2("libis_func_var_mul",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

/**
 @if en
 @brief Compute the least common multiple of two variable products.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_var_lcm(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_lcm()
 @else
 @brief 二つの変数積の最小公倍数を求める。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_var_lcm(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_lcm()
 @endif
 */
func_t *libis_func_var_lcm(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(libis_func_is_var(f1) && libis_func_is_var(f2)){
    n=libis_func_var_size(f1);
    m=libis_func_var_size(f2);
    if(n>INT_MAX-m) LIBIS_FAIL();
    f=libis_func_var(n+m);
    libis_ivec_copy(n,f->p.var->num,f1->p.var->num);
    libis_ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    libis_ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    libis_ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    f=libis_func_var_check_lcm(f);
  }else{ FUNC_ERROR_ARG2("libis_func_var_lcm",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

// f=f1/f2
/**
 @if en
 @brief Evaluate `f1 / f2` (var div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Use normalized products. Exponent differences must fit in int. Retain separate references for repeated operands.
 @code{.c}
 func_t * result = libis_func_var_div(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_mul()
 @else
 @brief `f1 / f2` を計算（変数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 正規化した変数積を渡す。指数の差は int の範囲内とする。同じ式を渡す場合は別々に参照を保持する。
 @code{.c}
 func_t * result = libis_func_var_div(f1, f2);
 @endcode
 @see libis_func_is_var(), libis_func_var_size(), libis_func_var(), libis_ivec_copy(), libis_func_var_check_mul()
 @endif
 */
func_t *libis_func_var_div(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(libis_func_is_var(f1) && libis_func_is_var(f2)){
    n=libis_func_var_size(f1);
    m=libis_func_var_size(f2);
    if(n>INT_MAX-m) LIBIS_FAIL();
    f=libis_func_var(n+m);
    libis_ivec_copy(n,f->p.var->num,f1->p.var->num);
    libis_ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    libis_ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    libis_ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    for(int j=n;j<n+m;j++){
      if(f->p.var->pow[j]!=INT_MIN){
        f->p.var->pow[j]=-f->p.var->pow[j];
      }else{
        /* Subtract INT_MIN before negation when the numerator cancels it. */
        int k=0;
        while(k<n && f->p.var->num[k]!=f->p.var->num[j]) k++;
        if(k==n || f->p.var->pow[k]>=0) LIBIS_FAIL();
        f->p.var->pow[k]-=INT_MIN;
        f->p.var->pow[j]=0;
      }
    }
    f=libis_func_var_check_mul(f);
  }else{ FUNC_ERROR_ARG2("libis_func_var_div",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}


//////// private /////////////////////////////////////

/**
 @if en
 @brief Raise the variable product to the integer power p.
 @param[in] f Transfer one owned reference.
 @param[in] p Integer power. Each resulting exponent must fit in int.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_var_pow_n(f, p);
 @endcode
 @see libis_func_is_var(), libis_func_one(), libis_func_clone(), libis_func_var_size(), libis_func_del()
 @else
 @brief 変数積を整数 p 乗する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] p 整数の指数。各変数の計算後の指数は int の範囲内とする。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_var_pow_n(f, p);
 @endcode
 @see libis_func_is_var(), libis_func_one(), libis_func_clone(), libis_func_var_size(), libis_func_del()
 @endif
 */
func_t *libis_func_var_pow_n(func_t *f, int p)
{
  int i;
  func_t *g=NULL;
  if(libis_func_is_var(f)){
    if(p==0){ g=libis_func_one(); }
    else if(p==1){ g=FR(f); }
    else{
      g=libis_func_clone(FR(f));
      for(i=0; i<libis_func_var_size(g); i++){ long long power=(long long)g->p.var->pow[i]*p;
        if(power<INT_MIN || power>INT_MAX) LIBIS_FAIL();
        g->p.var->pow[i]=(int)power; }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_var_pow_n",f); }
  f=libis_func_del(f);
  return g;
}

//private//////////////////////////////////////////////////


/**
 @if en
 @brief Return the sum of the exponents.
 @param[in] f Expression node f.
 @return Exponent sum clamped to the int range.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_degree(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 指数の合計を返す。
 @param[in] f 式ノード f。
 @return 指数の総和を int の上下限で制限した値。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_degree(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_degree(func_t *f)                              //次数の出力
{
  if(!libis_func_is_var(f)) { FUNC_ERROR_ARG1("libis_func_var_degree",f); }
  return libis_ivec_sum(libis_func_var_size(f),f->p.var->pow);
}


/**
 @if en
 @brief Compare in graded lexicographic order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return −1, 0 or 1 when f is less than, equal to or greater than g, respectively.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_cmp_grlex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 次数付き辞書式順序で比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return f が g より小さければ −1、等しければ 0、大きければ 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_cmp_grlex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_cmp_grlex(func_t *f, func_t *g)
{
  long long n=0,m=0;
  if(!libis_func_is_var(f) || !libis_func_is_var(g)) { FUNC_ERROR_ARG2("libis_func_var_cmp_grlex",f,g); }
  for(int i=0;i<libis_func_var_size(f);i++) n+=f->p.var->pow[i];
  for(int i=0;i<libis_func_var_size(g);i++) m+=g->p.var->pow[i];
  if(n<m)  return -1;
  if(n>m)  return +1;
  return libis_func_var_cmp_lex(f,g);
}

/**
 @if en
 @brief Compare in lexicographic order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return −1, 0 or 1 when f is less than, equal to or greater than g, respectively.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_cmp_lex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 辞書式順序で比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return f が g より小さければ −1、等しければ 0、大きければ 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_cmp_lex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_cmp_lex(func_t *f, func_t *g)
{
  int i,j,a,b;
  i=0; j=0;
  if(!libis_func_is_var(f) || !libis_func_is_var(g)) { FUNC_ERROR_ARG2("libis_func_var_cmp_lex",f,g); }
  while(i<libis_func_var_size(f) || j<libis_func_var_size(g)){
    if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i] == g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=g->p.var->pow[j++];
    }else if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i] < g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=0;
    }else if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i] > g->p.var->num[j]){
      a=0; b=g->p.var->pow[j++];
    }else if(i>=libis_func_var_size(f) && j<libis_func_var_size(g)){
      a=0; b=g->p.var->pow[j++];
    }else if(j>=libis_func_var_size(g) && i<libis_func_var_size(f)){
      a=f->p.var->pow[i++]; b=0;
    }else{
      printf("Error!\n");
      a=0; b=0;
    }
    if(a<b) return -1;
    if(a>b) return +1;
  }
  return 0;
}

/**
 @if en
 @brief Compare in graded reverse lexicographic order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return −1, 0 or 1 when f is less than, equal to or greater than g, respectively.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_cmp_grevlex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 次数付き逆辞書式順序で比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return f が g より小さければ −1、等しければ 0、大きければ 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_cmp_grevlex(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_cmp_grevlex(func_t *f, func_t *g)
{
  if(!libis_func_is_var(f) || !libis_func_is_var(g)){ FUNC_ERROR_ARG2("libis_func_var_cmp_grevlex",f,g); }
  int i=libis_func_var_size(f)-1,j=libis_func_var_size(g)-1;
  long long degree=0;
  for(int k=0;k<=i;k++) degree+=f->p.var->pow[k];
  for(int k=0;k<=j;k++) degree-=g->p.var->pow[k];
  if(degree) return degree<0 ? -1 : 1;
  while(i>=0 || j>=0){
    int a=0,b=0;
    if(j<0 || (i>=0 && f->p.var->num[i]>g->p.var->num[j])) a=f->p.var->pow[i--];
    else if(i<0 || f->p.var->num[i]<g->p.var->num[j]) b=g->p.var->pow[j--];
    else{ a=f->p.var->pow[i--]; b=g->p.var->pow[j--]; }
    if(a!=b) return a<b ? 1 : -1;
  }
  return 0;
}

/**
 @if en
 @brief Compare variable products using the selected monomial order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return −1, 0 or 1 when f is less than, equal to or greater than g, respectively.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_cmp(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_get_mono_order()
 @else
 @brief 指定された単項式順序で変数積を比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return f が g より小さければ −1、等しければ 0、大きければ 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_cmp(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_get_mono_order()
 @endif
 */
int libis_func_var_cmp(func_t *f, func_t *g)
{
  if(!libis_func_is_var(f) || !libis_func_is_var(g)) { FUNC_ERROR_ARG2("libis_func_var_cmp",f,g); }
  if(libis_func_get_mono_order()==FUNC_MONO_LEX)          { return libis_func_var_cmp_lex(f,g);  }
  else if(libis_func_get_mono_order()==FUNC_MONO_GRLEX)   { return libis_func_var_cmp_grlex(f,g);  }
  else if(libis_func_get_mono_order()==FUNC_MONO_GREVLEX) { return libis_func_var_cmp_grevlex(f,g);  }
  else                                              { return libis_func_var_cmp_grlex(f,g);  }
}

//////////////////////////////////////////////////////////////////////////////////

// 変数の個数を数える
/**
 @if en
 @brief Count distinct variable indices.
 @param[in] f Expression node f.
 @return Count, zero for numeric constants, or −1 for empty products and other nodes.
 @code{.c}
 int result = libis_func_var_n_var(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_var_size()
 @else
 @brief 異なる変数番号の個数を返す。
 @param[in] f 式ノード f。
 @return 異なる番号の個数。数値定数なら 0、空の積やその他のノードなら −1。
 @code{.c}
 int result = libis_func_var_n_var(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_n_var(func_t *f)
{
  int count=0;
  if(libis_func_is_number(f)) return 0;
  if(!libis_func_is_var(f) || libis_func_var_size(f)==0) return -1;
  for(int i=0;i<libis_func_var_size(f);i++){
    int j=0;
    while(j<i && f->p.var->num[j]!=f->p.var->num[i]) j++;
    if(j==i) count++;
  }
  return count;
}

///////////////////////////////////////////

//第n関数が存在するか
/**
 @if en
 @brief Test whether variable number n occurs in f.
 @param[in] f Expression node f.
 @param[in] n Variable number to locate.
 @return Result of type int.
 @code{.c}
 int result = libis_func_var_exist_varn(f, n);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_var_size()
 @else
 @brief 変数番号 n が f に現れるかを判定する。
 @param[in] f 式ノード f。
 @param[in] n 検索する変数番号。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_var_exist_varn(f, n);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_exist_varn(func_t *f, int n)
{
  int i;
  if(libis_func_is_number(f)) return 0;
  if(!libis_func_is_var(f)) return 0;
  for(i=0; i<libis_func_var_size(f); i++){
    if(f->p.var->num[i]==n){ return 1; }
  }
  return 0;
}

/**
 @if en
 @brief Return the first index of variable n, or -1 if absent.
 @param[in] f Expression node f.
 @param[in] n Variable number to locate.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_var_get_index(f, n);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 変数番号 n の最初の添字を返す。見つからない場合は -1。
 @param[in] f 式ノード f。
 @param[in] n 検索する変数番号。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_var_get_index(f, n);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_get_index(func_t *f, int n)
{
  int i;
  if(!libis_func_is_var(f)){ FUNC_ERROR_ARG1("libis_func_var_get_index",f); }
  for(i=0; i<libis_func_var_size(f); i++){
    if(f->p.var->num[i]==n){ return i; }
  }
  return -1;
}

///////////////////////////////////////////


//１変数多項式の判定 文字番号出力
/**
 @if en
 @brief Return the unique variable number of a univariate expression, or -1 otherwise.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_var1n(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_is_mono_not_num(), libis_func_is_poly()
 @else
 @brief 一変数式の変数番号を返す。それ以外は -1。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_var1n(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_var(), libis_func_is_mono_not_num(), libis_func_is_poly()
 @endif
 */
int libis_func_var1n(func_t *f)
{
  if(libis_func_is_number(f))return -1;
  if(libis_func_is_var(f))  return libis_func_var_var1n(f);
  if(libis_func_is_mono_not_num(f)) return libis_func_mono_var1n(f);
  if(libis_func_is_poly(f))         return libis_func_poly_var1n(f);
  return -1;
}

/**
 @if en
 @brief Return the sole variable number, or -1 for an empty or multivariate product.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_var_var1n(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief 変数番号が一種類ならその番号を返す。空の積または多変数の積なら -1。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_var_var1n(f);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_var1n(func_t *f)
{
  int i;
  if(!libis_func_is_var(f) || libis_func_var_size(f)==0) return -1;
  for(i=1; i<libis_func_var_size(f); i++){
    if(f->p.var->num[0]!=f->p.var->num[i]) return -1;
  }
  return f->p.var->num[0];
}

//varが割れるかどうか
/**
 @if en
 @brief Test whether the exponents of f permit division by g.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @code{.c}
 int result = libis_func_var_can_div(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @else
 @brief f の各指数が g による整除を許すか判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_var_can_div(f, g);
 @endcode
 @see libis_func_is_var(), libis_func_var_size()
 @endif
 */
int libis_func_var_can_div(func_t *f, func_t *g)
{
  int i,j,a,b;
  if(!libis_func_is_var(f) || !libis_func_is_var(g)) { return 0; }
  i=0; j=0;
  while(i<libis_func_var_size(f) || j<libis_func_var_size(g)){
    if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i]==g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=g->p.var->pow[j++];
      if(a<b)  return 0;                                             //割り算不可
    }else if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i] < g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=0;
      if(a<b)  return 0;
    }else if(i<libis_func_var_size(f) && j<libis_func_var_size(g) && f->p.var->num[i] > g->p.var->num[j]){
      a=0; b=g->p.var->pow[j++];
      if(a<b)  return 0;
    }else if(i>=libis_func_var_size(f) && j<libis_func_var_size(g)){
      a=0; b=g->p.var->pow[j++];
      if(a<b)  return 0;
    }else if(j>=libis_func_var_size(g) && i<libis_func_var_size(f)){
      a=f->p.var->pow[i++]; b=0;
      if(a<b)  return 0;
    }else{
      printf("Error!\n");
      a=0; b=0;
      return 0;
    }
  }
  return 1;                                                          //割り算可能
}

//EOF
