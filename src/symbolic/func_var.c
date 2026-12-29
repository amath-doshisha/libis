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

#define FR(F) func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

/**
 @if en
 @brief Parse var syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_var_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @else
 @brief 変数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_var_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split()
 @endif
 */
func_t *func_var_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^#%d+$",NULL,NULL)){ // variable
      a=strings_split(func_strings_at(f,0),"#",NULL,NULL,SPC);
      if(strings_size(a)==1){
	g=func_var1(atoi(strings_at(a,0)),1);
      }
    }else if(str_match(func_strings_at(f,0),"^#%d+%^%d+$",NULL,NULL)){ // variable with power
      a=strings_split(func_strings_at(f,0),"#^",NULL,NULL,SPC);
      if(strings_size(a)==2){
	g=func_var1(atoi(strings_at(a,0)),atoi(strings_at(a,1)));
      }
    }else if(str_match(func_strings_at(f,0),"^#%d+%^(%p?%d+)$",NULL,NULL)){ // variable with power
      a=strings_split(func_strings_at(f,0),"#^()",NULL,NULL,SPC);
      if(strings_size(a)==2){
	g=func_var1(atoi(strings_at(a,0)),atoi(strings_at(a,1)));
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Print the var representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_var_print(f);
 @endcode
 @see func_scope_vlist(), func_var_size(), func_var_num(), func_strings_size(), func_strings_at()
 @else
 @brief 変数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_var_print(f);
 @endcode
 @see func_scope_vlist(), func_var_size(), func_var_num(), func_strings_size(), func_strings_at()
 @endif
 */
void func_var_print(func_t *f)
{
  func_t *vars=NULL;
  int i;
  vars=func_scope_vlist(0);
  for(i=0; i<func_var_size(f); i++){
    if(vars!=NULL && func_var_num(f,i)>=0 && func_var_num(f,i)<(func_strings_size(vars))){
      printf("%s",func_strings_at(vars,func_var_num(f,i)));
    }else{
      printf("#%d",func_var_num(f,i));
    }
    func_print_hat(func_var_pow(f,i));
    if(i<func_var_size(f)-1) printf("*");
  }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Construct var p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_var_p_new(f);
 @endcode
 @see func_var_p_del()
 @else
 @brief 変数・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_var_p_new(f);
 @endcode
 @see func_var_p_del()
 @endif
 */
void func_var_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_var_p_del(f); }
  f->ptype=FUNC_P_VAR;
  f->p.mem=malloc(sizeof(func_var_struct));
  f->p.var->n=0;
  f->p.var->num=NULL;
  f->p.var->pow=NULL;
}

/**
 @if en
 @brief Symbolic expressions: var p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_p_del(f);
 @endcode
 @see func_ptype(), ivec_free()
 @else
 @brief 数式処理の変数・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_p_del(f);
 @endcode
 @see func_ptype(), ivec_free()
 @endif
 */
void func_var_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("func_var_p_del",f); }
  if(f->p.var!=NULL){
    f->p.var->num=ivec_free(f->p.var->num);
    f->p.var->pow=ivec_free(f->p.var->pow);
    free(f->p.var);
    f->p.var=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: var p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_p_clone(f, g);
 @endcode
 @see func_ptype(), func_var_p_del(), ivec_allocate(), ivec_copy()
 @else
 @brief 数式処理の変数・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_p_clone(f, g);
 @endcode
 @see func_ptype(), func_var_p_del(), ivec_allocate(), ivec_copy()
 @endif
 */
void func_var_p_clone(func_t *f, func_t *g)
{
  int n;
  if(func_ptype(g)!=FUNC_P_VAR){ FUNC_ERROR_ARG2("func_var_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_var_p_del(f); }
  f->ptype=FUNC_P_VAR;
  f->p.mem=malloc(sizeof(func_var_struct));
  n=g->p.var->n;
  f->p.var->n=n;
  f->p.var->num=ivec_allocate(n);
  f->p.var->pow=ivec_allocate(n);
  ivec_copy(n,f->p.var->num,g->p.var->num);
  ivec_copy(n,f->p.var->pow,g->p.var->pow);
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: var p resize.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_p_resize(f, n);
 @endcode
 @see func_ptype(), func_var_p_new(), ivec_free(), ivec_allocate()
 @else
 @brief 数式処理の変数・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_p_resize(f, n);
 @endcode
 @see func_ptype(), func_var_p_new(), ivec_free(), ivec_allocate()
 @endif
 */
void func_var_p_resize(func_t *f, int n)
{
  if(func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("func_var_p_resize",f); }
  if(f->p.var==NULL){ func_var_p_new(f); }
  if(n>0){
    f->p.var->num=ivec_free(f->p.var->num);
    f->p.var->pow=ivec_free(f->p.var->pow);
    f->p.var->n=n;
    f->p.var->num=ivec_allocate(n);
    f->p.var->pow=ivec_allocate(n);
  }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: var size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.var->n`.
 @code{.c}
 int result = func_var_size(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の変数・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.var->n`。
 @code{.c}
 int result = func_var_size(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_var_size(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_VAR){ FUNC_ERROR_ARG1("func_var_size",f); }
  return f->p.var->n;
}

/**
 @if en
 @brief Symbolic expressions: var num.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.var->num[i]`.
 @code{.c}
 int result = func_var_num(f, i);
 @endcode
 @see func_ptype(), func_var_size()
 @else
 @brief 数式処理の変数・番号。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.var->num[i]`。
 @code{.c}
 int result = func_var_num(f, i);
 @endcode
 @see func_ptype(), func_var_size()
 @endif
 */
int func_var_num(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_VAR || f->p.var==NULL || f->p.var->num==NULL || i<0 || i>=func_var_size(f)){ FUNC_ERROR_ARG1("func_var_num",f); }
  return f->p.var->num[i];
}

/**
 @if en
 @brief Symbolic expressions: var pow.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.var->pow[i]`.
 @code{.c}
 int result = func_var_pow(f, i);
 @endcode
 @see func_ptype(), func_var_size()
 @else
 @brief 数式処理の変数・べき。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.var->pow[i]`。
 @code{.c}
 int result = func_var_pow(f, i);
 @endcode
 @see func_ptype(), func_var_size()
 @endif
 */
int func_var_pow(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_VAR || f->p.var==NULL || f->p.var->pow==NULL || i<0 || i>=func_var_size(f)){ FUNC_ERROR_ARG1("func_var_pow",f); }
  return f->p.var->pow[i];
}

/////////////////////////////////////////////////////

static char *__func_var="@#";

/**
 @if en
 @brief Symbolic expressions: var.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_var(n);
 @endcode
 @see func_new(), func_var_p_resize()
 @else
 @brief 数式処理の変数。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var(n);
 @endcode
 @see func_new(), func_var_p_resize()
 @endif
 */
func_t *func_var(int n)
{
  func_t *f=NULL;
  f=func_new(__func_var);
  func_var_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Form variable var raised to pow, simplifying exponent zero to one.
 @param[in] var Variable identifier or expression.
 @param[in] pow Exponent.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_one()`, `f`.
 @code{.c}
 func_t * result = func_var1(var, pow);
 @endcode
 @see func_var()
 @else
 @brief 番号 var の変数の pow 乗を作り、指数ゼロなら定数1に簡約。
 @param[in] var 変数番号または変数式。
 @param[in] pow 指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_one()`, `f`。
 @code{.c}
 func_t * result = func_var1(var, pow);
 @endcode
 @see func_var()
 @endif
 */
func_t *func_var1(int var, int pow)
{
  func_t *f=NULL;
  if(pow==0) return func_one();
  if(var>=0){
    f=func_var(1);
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
 @details Return expressions include `func_is(f,__func_var)`.
 @code{.c}
 int result = func_is_var(f);
 @endcode
 @see func_var.c
 @else
 @brief 変数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_var)`。
 @code{.c}
 int result = func_is_var(f);
 @endcode
 @see func_var.c
 @endif
 */
int func_is_var(func_t *f)
{
  return func_is(f,__func_var);
}

/**
 @if en
 @brief Test for 1var.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(f!=NULL&&func_is_var(f)&&func_var_size(f)==1&&func_var_pow(f,0)==1)`.
 @code{.c}
 int result = func_is_1var(f);
 @endcode
 @see func_is_var(), func_var_size(), func_var_pow()
 @else
 @brief 1varかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(f!=NULL&&func_is_var(f)&&func_var_size(f)==1&&func_var_pow(f,0)==1)`。
 @code{.c}
 int result = func_is_1var(f);
 @endcode
 @see func_is_var(), func_var_size(), func_var_pow()
 @endif
 */
int func_is_1var(func_t *f)
{
  return (f!=NULL && func_is_var(f) && func_var_size(f)==1 && func_var_pow(f,0)==1);
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for var.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_VAR`, `ptype = FUNC_P_VAR`, `print = func_var_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_var_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief var の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_VAR`, `ptype = FUNC_P_VAR`, `print = func_var_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_var_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_var_new(void)
{
  func_t *f=func_builtin_new(__func_var);
  func_builtin_p(f)->order=FUNC_ORDER_VAR;
  func_builtin_p(f)->ptype=FUNC_P_VAR;
  func_builtin_p(f)->p_new=func_var_p_new;
  func_builtin_p(f)->p_del=func_var_p_del;
  func_builtin_p(f)->p_clone=func_var_p_clone;
  func_builtin_p(f)->p_cmp=func_var_cmp;
  func_builtin_p(f)->print=func_var_print;
  return f;
}


//private///////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: var sort.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_sort(f);
 @endcode
 @see func_is_var(), ivec_allocate(), func_var_size(), ivec_sort(), ivec_relocate()
 @else
 @brief 数式処理の変数・整列。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_sort(f);
 @endcode
 @see func_is_var(), ivec_allocate(), func_var_size(), ivec_sort(), ivec_relocate()
 @endif
 */
void func_var_sort(func_t *f)
{
  int *I=NULL;
  if(func_is_var(f)){
    I=ivec_allocate(func_var_size(f));
    ivec_sort(func_var_size(f),f->p.var->num,I);
    ivec_relocate(func_var_size(f),f->p.var->pow,I);
    I=ivec_free(I);
  }else{ FUNC_ERROR_ARG1("func_var_sort",f); }
}


/**
 @if en
 @brief Symbolic expressions: var mv pow mul.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_mv_pow_mul(f);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・多変数・べき・積。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_mv_pow_mul(f);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
void func_var_mv_pow_mul(func_t *f)
{
  int i,j,flag;
  if(func_is_var(f)){
    for(i=0; i<(func_var_size(f))-1; i++){
      flag=1;
      if(f->p.var->pow[i]==0) flag=0;
      for(j=i+1; flag && j<func_var_size(f); j++){
	if(f->p.var->num[i]==f->p.var->num[j]){
	  f->p.var->pow[j]+=f->p.var->pow[i];
	  f->p.var->pow[i]=0;
	  flag=0;
	}
      }
    }
  }else{ FUNC_ERROR_ARG1("func_var_mv_pow_mul",f); }
}

/**
 @if en
 @brief Symbolic expressions: var mv pow lcm.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_mv_pow_lcm(f);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・多変数・べき・最小公倍数。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_mv_pow_lcm(f);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
void func_var_mv_pow_lcm(func_t *f)
{
  int i,j,flag;
  if(func_is_var(f)){
    for(i=0; i<(func_var_size(f))-1; i++){
      flag=1;
      for(j=i+1; flag && j<func_var_size(f); j++){
	if(f->p.var->num[i]==f->p.var->num[j]){
	  if(f->p.var->pow[i] >= f->p.var->pow[j]){
	    f->p.var->pow[j]=f->p.var->pow[i];
	  }
	  f->p.var->pow[i]=0;
	  flag=0;
	}
      }
    }
  }else{ FUNC_ERROR_ARG1("func_var_mv_pow_lcm",f); }
}


/**
 @if en
 @brief Symbolic expressions: var replace.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @param[in] num Argument `int *num`.
 @param[in] pow Exponent.
 @details No return value.
 @code{.c}
 func_var_replace(f, n, num, pow);
 @endcode
 @see ivec_free()
 @else
 @brief 数式処理の変数・置換。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @param[in] num 引数 num（宣言の型を使用）。
 @param[in] pow 指数。
 @details 戻り値なし。
 @code{.c}
 func_var_replace(f, n, num, pow);
 @endcode
 @see ivec_free()
 @endif
 */
void func_var_replace(func_t *f, int n, int *num, int *pow)
{
  f->p.var->num=ivec_free(f->p.var->num);
  f->p.var->pow=ivec_free(f->p.var->pow);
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
 @brief Symbolic expressions: var rm pow0.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_var_rm_pow0(f);
 @endcode
 @see func_is_var(), ivec_allocate_index_if_not(), func_var_size(), func_var_replace(), ivec_allocate()
 @else
 @brief 数式処理の変数・除去・指数0。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_var_rm_pow0(f);
 @endcode
 @see func_is_var(), ivec_allocate_index_if_not(), func_var_size(), func_var_replace(), ivec_allocate()
 @endif
 */
void func_var_rm_pow0(func_t *f)
{
  int n,*I=NULL,*pow=NULL,*num=NULL;
  if(func_is_var(f)){
    I=ivec_allocate_index_if_not(func_var_size(f),f->p.var->pow,0,&n);
    if(n>=func_var_size(f)){
      // do nothing
    }else if(n<=0){
      func_var_replace(f,0,NULL,NULL);
    }else{
      num=ivec_allocate(n);
      pow=ivec_allocate(n);
      ivec_copy_index(n,num,f->p.var->num,I);
      ivec_copy_index(n,pow,f->p.var->pow,I);
      func_var_replace(f,n,num,pow);
    }
    I=ivec_free(I);
  }else{ FUNC_ERROR_ARG1("func_var_rm_pow0",f); }
}

/**
 @if en
 @brief Symbolic expressions: var check mul.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_var_check_mul(f);
 @endcode
 @see func_is_var(), func_var_sort(), func_var_mv_pow_mul(), func_var_rm_pow0(), func_var_size()
 @else
 @brief 数式処理の変数・検査・積。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var_check_mul(f);
 @endcode
 @see func_is_var(), func_var_sort(), func_var_mv_pow_mul(), func_var_rm_pow0(), func_var_size()
 @endif
 */
func_t *func_var_check_mul(func_t *f)
{
  if(func_is_var(f)){
    func_var_sort(f);
    func_var_mv_pow_mul(f);
    func_var_rm_pow0(f);
    if(func_var_size(f)<=0){ f=func_del(f); f=func_one(); }
  }else{ FUNC_ERROR_ARG1("func_var_check_mul",f); }
  return f;
}

/**
 @if en
 @brief Symbolic expressions: var check lcm.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_var_check_lcm(f);
 @endcode
 @see func_is_var(), func_var_sort(), func_var_mv_pow_lcm(), func_var_rm_pow0(), func_var_size()
 @else
 @brief 数式処理の変数・検査・最小公倍数。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var_check_lcm(f);
 @endcode
 @see func_is_var(), func_var_sort(), func_var_mv_pow_lcm(), func_var_rm_pow0(), func_var_size()
 @endif
 */
func_t *func_var_check_lcm(func_t *f)
{
  if(func_is_var(f)){
    func_var_sort(f);
    func_var_mv_pow_lcm(f);
    func_var_rm_pow0(f);
    if(func_var_size(f)<=0){ f=func_del(f); f=func_one(); }
  }else{ FUNC_ERROR_ARG1("func_var_check_lcm",f); }
  return f;
}

//////// private ////////////////

/**
 @if en
 @brief Evaluate `f1 * f2` (var mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_var_mul(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), func_var_check_mul()
 @else
 @brief `f1 * f2` を計算（変数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var_mul(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), func_var_check_mul()
 @endif
 */
func_t *func_var_mul(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(func_is_var(f1) && func_is_var(f2)){
    n=func_var_size(f1);
    m=func_var_size(f2);
    f=func_var(n+m);
    ivec_copy(n,f->p.var->num,f1->p.var->num);
    ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    f=func_var_check_mul(f);
  }else{ FUNC_ERROR_ARG2("func_var_mul",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

/**
 @if en
 @brief Symbolic expressions: var lcm.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_var_lcm(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), func_var_check_lcm()
 @else
 @brief 数式処理の変数・最小公倍数。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var_lcm(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), func_var_check_lcm()
 @endif
 */
func_t *func_var_lcm(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(func_is_var(f1) && func_is_var(f2)){
    n=func_var_size(f1);
    m=func_var_size(f2);
    f=func_var(n+m);
    ivec_copy(n,f->p.var->num,f1->p.var->num);
    ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    f=func_var_check_lcm(f);
  }else{ FUNC_ERROR_ARG2("func_var_lcm",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

// f=f1/f2
/**
 @if en
 @brief Evaluate `f1 / f2` (var div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_var_div(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), ivec_scale()
 @else
 @brief `f1 / f2` を計算（変数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var_div(f1, f2);
 @endcode
 @see func_is_var(), func_var_size(), func_var(), ivec_copy(), ivec_scale()
 @endif
 */
func_t *func_var_div(func_t *f1, func_t *f2)
{
  int n,m;
  func_t *f=NULL;
  if(func_is_var(f1) && func_is_var(f2)){
    n=func_var_size(f1);
    m=func_var_size(f2);
    f=func_var(n+m);
    ivec_copy(n,f->p.var->num,f1->p.var->num);
    ivec_copy(n,f->p.var->pow,f1->p.var->pow);
    ivec_copy(m,f->p.var->num+n,f2->p.var->num);
    ivec_copy(m,f->p.var->pow+n,f2->p.var->pow);
    ivec_scale(m,f->p.var->pow+n,-1);
    f=func_var_check_mul(f);
  }else{ FUNC_ERROR_ARG2("func_var_div",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}


//////// private /////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: var pow n.
 @param[in] f Transfer one owned reference.
 @param[in] p Argument `int p`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_var_pow_n(f, p);
 @endcode
 @see func_is_var(), func_one(), func_clone(), func_var_size(), func_del()
 @else
 @brief 数式処理の変数・べき・整数指数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] p 引数 p（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_var_pow_n(f, p);
 @endcode
 @see func_is_var(), func_one(), func_clone(), func_var_size(), func_del()
 @endif
 */
func_t *func_var_pow_n(func_t *f, int p)
{
  int i;
  func_t *g=NULL;
  if(func_is_var(f)){
    if(p==0){ g=func_one(); }
    else if(p==1){ g=FR(f); }
    else{
      g=func_clone(FR(f));
      for(i=0; i<func_var_size(g); i++){ g->p.var->pow[i]*=p; }
    }
  }else{ FUNC_ERROR_ARG1("func_var_pow_n",f); }
  f=func_del(f);
  return g;
}

//private//////////////////////////////////////////////////


/**
 @if en
 @brief Symbolic expressions: var degree.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `ivec_sum(func_var_size(f),f->p.var->pow)`.
 @code{.c}
 int result = func_var_degree(f);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・次数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `ivec_sum(func_var_size(f),f->p.var->pow)`。
 @code{.c}
 int result = func_var_degree(f);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
int func_var_degree(func_t *f)                              //次数の出力
{
  if(!func_is_var(f)) { FUNC_ERROR_ARG1("func_var_degree",f); }
  return ivec_sum(func_var_size(f),f->p.var->pow);
}


/**
 @if en
 @brief Symbolic expressions: var cmp grlex.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `-1`, `+1`, `func_var_cmp_lex(f,g)`.
 @code{.c}
 int result = func_var_cmp_grlex(f, g);
 @endcode
 @see func_is_var(), func_var_degree()
 @else
 @brief 数式処理の変数・比較・次数付き辞書式順序。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `-1`, `+1`, `func_var_cmp_lex(f,g)`。
 @code{.c}
 int result = func_var_cmp_grlex(f, g);
 @endcode
 @see func_is_var(), func_var_degree()
 @endif
 */
int func_var_cmp_grlex(func_t *f, func_t *g)
{
  int n,m;
  if(!func_is_var(f) || !func_is_var(g)) { FUNC_ERROR_ARG2("func_var_cmp_grlex",f,g); }
  n=func_var_degree(f);
  m=func_var_degree(g);
  if(n<m)  return -1;
  if(n>m)  return +1;
  return func_var_cmp_lex(f,g);
}

/**
 @if en
 @brief Symbolic expressions: var cmp lex.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `-1`, `+1`, `0`.
 @code{.c}
 int result = func_var_cmp_lex(f, g);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・比較・辞書式順序。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `-1`, `+1`, `0`。
 @code{.c}
 int result = func_var_cmp_lex(f, g);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
int func_var_cmp_lex(func_t *f, func_t *g)
{
  int i,j,a,b;
  i=0; j=0;
  if(!func_is_var(f) || !func_is_var(g)) { FUNC_ERROR_ARG2("func_var_cmp_lex",f,g); }
  while(i<func_var_size(f) || j<func_var_size(g)){
    if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i] == g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=g->p.var->pow[j++];
    }else if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i] < g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=0;
    }else if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i] > g->p.var->num[j]){
      a=0; b=g->p.var->pow[j++];
    }else if(i>=func_var_size(f) && j<func_var_size(g)){
      a=0; b=g->p.var->pow[j++];
    }else if(j>=func_var_size(g) && i<func_var_size(f)){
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
 @brief Symbolic expressions: var cmp grevlex.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `-1`, `+1`, `0`.
 @code{.c}
 int result = func_var_cmp_grevlex(f, g);
 @endcode
 @see func_is_var(), func_var_degree(), func_var_size()
 @else
 @brief 数式処理の変数・比較・次数付き逆辞書式順序。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `-1`, `+1`, `0`。
 @code{.c}
 int result = func_var_cmp_grevlex(f, g);
 @endcode
 @see func_is_var(), func_var_degree(), func_var_size()
 @endif
 */
int func_var_cmp_grevlex(func_t *f, func_t *g)
{
  int i,j,n,m,a,b;
  if(!func_is_var(f) || !func_is_var(g)) { FUNC_ERROR_ARG2("func_var_cmp_grevlex",f,g); }
  n=func_var_degree(f);
  m=func_var_degree(g);
  if(n<m)  return -1;
  if(n>m)  return +1;
  i=func_var_size(f)-1; j=func_var_size(g)-1;
  while(i>=0 || j>=0){
    if(i>=0 && j>=0 && f->p.var->num[i] == g->p.var->num[j]){
      a=f->p.var->pow[i--]; b=g->p.var->pow[j--];
    }else if(i>=0 && j>=0 && f->p.var->num[i] < g->p.var->num[j]){
      a=0; b=g->p.var->pow[j];
    }else if(i>=0 && j>=0 && f->p.var->num[i] > g->p.var->num[j]){
      a=f->p.var->pow[i]; b=0;
    }else if(i<0 && j>0){
      a=0; b=g->p.var->pow[j--];
    }else if(j<0 && i>0){
      a=f->p.var->pow[i--]; b=0;
    }else{
      printf("Error!\n");
      a=0; b=0;
    }
    if(a<b) return +1;
    if(a>b) return -1;
  }
  return 0;
}

/**
 @if en
 @brief Compare var operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `func_var_cmp_lex(f,g)`, `func_var_cmp_grlex(f,g)`, `func_var_cmp_grevlex(f,g)`.
 @code{.c}
 int result = func_var_cmp(f, g);
 @endcode
 @see func_is_var(), func_get_mono_order()
 @else
 @brief 変数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_var_cmp_lex(f,g)`, `func_var_cmp_grlex(f,g)`, `func_var_cmp_grevlex(f,g)`。
 @code{.c}
 int result = func_var_cmp(f, g);
 @endcode
 @see func_is_var(), func_get_mono_order()
 @endif
 */
int func_var_cmp(func_t *f, func_t *g)
{
  if(!func_is_var(f) || !func_is_var(g)) { FUNC_ERROR_ARG2("func_var_cmp",f,g); }
  if(func_get_mono_order()==FUNC_MONO_LEX)          { return func_var_cmp_lex(f,g);  }
  else if(func_get_mono_order()==FUNC_MONO_GRLEX)   { return func_var_cmp_grlex(f,g);  }
  else if(func_get_mono_order()==FUNC_MONO_GREVLEX) { return func_var_cmp_grevlex(f,g);  }
  else                                              { return func_var_cmp_grlex(f,g);  }
}

//////////////////////////////////////////////////////////////////////////////////

// 変数の個数を数える
/**
 @if en
 @brief Symbolic expressions: var n var.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `0`, `-1`, `count`.
 @code{.c}
 int result = func_var_n_var(f);
 @endcode
 @see func_is_number(), func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・整数指数・変数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `0`, `-1`, `count`。
 @code{.c}
 int result = func_var_n_var(f);
 @endcode
 @see func_is_number(), func_is_var(), func_var_size()
 @endif
 */
int func_var_n_var(func_t *f)
{
  int i,count=1;
  if(func_is_number(f)) return 0;
  if(!func_is_var(f)) return -1;
  else{
    for(i=1; i<func_var_size(f); i++){
      if(f->p.var->num[0]!=f->p.var->num[i]) count=count+1;
    } 
  }
  return count;
}

///////////////////////////////////////////

//第n関数が存在するか
/**
 @if en
 @brief Symbolic expressions: var exist varn.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result of type int.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_var_exist_varn(f, n);
 @endcode
 @see func_is_number(), func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・存在・変数番号。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return int 型の結果。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_var_exist_varn(f, n);
 @endcode
 @see func_is_number(), func_is_var(), func_var_size()
 @endif
 */
int func_var_exist_varn(func_t *f, int n)
{
  int i;
  if(func_is_number(f)) return 0;
  if(!func_is_var(f)) return 0;
  for(i=0; i<func_var_size(f); i++){
    if(f->p.var->num[i]==n){ return 1; }
  }
  return 0;
}

/**
 @if en
 @brief Symbolic expressions: var get index.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `i`, `-1`.
 @code{.c}
 int result = func_var_get_index(f, n);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・取得・添字。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `i`, `-1`。
 @code{.c}
 int result = func_var_get_index(f, n);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
int func_var_get_index(func_t *f, int n)
{
  int i;
  if(!func_is_var(f)){ FUNC_ERROR_ARG1("func_var_get_index",f); }
  for(i=0; i<func_var_size(f); i++){
    if(f->p.var->num[i]==n){ return i; }
  }
  return -1;
}

///////////////////////////////////////////


//１変数多項式の判定 文字番号出力
/**
 @if en
 @brief Symbolic expressions: var1n.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `-1`, `func_var_var1n(f)`, `func_mono_var1n(f)`, `func_poly_var1n(f)`.
 @code{.c}
 int result = func_var1n(f);
 @endcode
 @see func_is_number(), func_is_var(), func_is_mono_not_num(), func_is_poly()
 @else
 @brief 数式処理の単一変数番号。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `-1`, `func_var_var1n(f)`, `func_mono_var1n(f)`, `func_poly_var1n(f)`。
 @code{.c}
 int result = func_var1n(f);
 @endcode
 @see func_is_number(), func_is_var(), func_is_mono_not_num(), func_is_poly()
 @endif
 */
int func_var1n(func_t *f)
{
  if(func_is_number(f))return -1;
  if(func_is_var(f))  return func_var_var1n(f);
  if(func_is_mono_not_num(f)) return func_mono_var1n(f);
  if(func_is_poly(f))         return func_poly_var1n(f);
  return -1;
}

/**
 @if en
 @brief Symbolic expressions: var var1n.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `-1`, `f->p.var->num[0]`.
 @code{.c}
 int result = func_var_var1n(f);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・単一変数番号。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `-1`, `f->p.var->num[0]`。
 @code{.c}
 int result = func_var_var1n(f);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
int func_var_var1n(func_t *f)
{
  int i;
  if(!func_is_var(f)) return -1;
  for(i=1; i<func_var_size(f); i++){
    if(f->p.var->num[0]!=f->p.var->num[i]) return -1;
  }
  return f->p.var->num[0];
}

//varが割れるかどうか
/**
 @if en
 @brief Symbolic expressions: var can div.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_var_can_div(f, g);
 @endcode
 @see func_is_var(), func_var_size()
 @else
 @brief 数式処理の変数・可否・商。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_var_can_div(f, g);
 @endcode
 @see func_is_var(), func_var_size()
 @endif
 */
int func_var_can_div(func_t *f, func_t *g)
{
  int i,j,a,b;
  if(!func_is_var(f) || !func_is_var(g)) { return 0; }
  i=0; j=0;
  while(i<func_var_size(f) || j<func_var_size(g)){
    if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i]==g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=g->p.var->pow[j++];
      if(a<b)  return 0;                                             //割り算不可
    }else if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i] < g->p.var->num[j]){
      a=f->p.var->pow[i++]; b=0;
      if(a<b)  return 0;
    }else if(i<func_var_size(f) && j<func_var_size(g) && f->p.var->num[i] > g->p.var->num[j]){
      a=0; b=g->p.var->pow[j++];
      if(a<b)  return 0;
    }else if(i>=func_var_size(f) && j<func_var_size(g)){
      a=0; b=g->p.var->pow[j++];
      if(a<b)  return 0;
    }else if(j>=func_var_size(g) && i<func_var_size(f)){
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
