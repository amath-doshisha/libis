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

#define FR(F)      func_retain(F)
#define FGET_SP(f) (func_get_split_part(f))
#define FGET_NB(f) (func_evalf_part(f))


//////////////////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"
#define N0 "["
#define N1 "]"

/**
 @if en
 @brief Parse list syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_list_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split_mask()
 @else
 @brief リストの構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_list_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split_mask()
 @endif
 */
func_t *func_list_script(func_t *f)
{
  int i,j;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^{%m+}$",BLK0,BLK1)){
      a=strings_split_mask(func_strings_at(f,0),BLK0,BLK1,SPC);
      if(strings_size(a)==1){
	b=strings_split(strings_at(a,0),",",BLK0,BLK1,SPC);
	g=func_list(strings_size(b));
	for(i=0; i<func_asize(g); i++){
	  func_aset(g,i,func_script(strings_at(b,i)));
	}
      }
    }else if(str_match(func_strings_at(f,0),"^[%m+]$",BLK0,BLK1)){
      a=strings_split_mask(func_strings_at(f,0),N0,N1,SPC);
      if(strings_size(a)==1){
	strings_item_replace(a,0,strings_split(strings_at(a,0),";",N0,N1,SPC));
	if(strings_size(a)==1){
	  b=strings_split(strings_at(a,0),", ",NULL,NULL,SPC);
	  g=func_list(strings_size(b));
	  for(i=0; i<func_asize(g); i++){
	    func_aset(g,i,func_script(strings_at(b,i)));
	  }
	}else if(strings_size(a)>1){
	  g=func_list(strings_size(a));
	  for(i=0; i<strings_size(a); i++){
	    b=strings_split(strings_at(a,i),", ",NULL,NULL,SPC);
	    func_aset(g,i,func_list(strings_size(b)));	    
	    for(j=0; j<strings_size(b); j++){
	      func_aset(func_aget(g,i),j,func_script(strings_at(b,j)));
	    }
	  }
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  b=strings_del(b);
  return g;
}


////////////////////////////////////////////////////

/**
 @if en
 @brief Print the list representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_list_print(f);
 @endcode
 @see func_asize(), func_print(), func_aget()
 @else
 @brief リストを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_list_print(f);
 @endcode
 @see func_asize(), func_print(), func_aget()
 @endif
 */
void func_list_print(func_t *f)
{
  int i;
  printf("{");
  for(i=0; i<func_asize(f); i++){
    func_print(func_aget(f,i));
    if(i<(func_asize(f))-1) printf(", ");
  }
  printf("}");
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: var1 list.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_var1_list(n);
 @endcode
 @see func_list(), func_aset(), func_var1()
 @else
 @brief 数式処理の単一変数・リスト。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_var1_list(n);
 @endcode
 @see func_list(), func_aset(), func_var1()
 @endif
 */
func_t *func_var1_list(int n)
{
  int i=0;
  func_t *f=NULL;
  f=func_list(n);
  for(i=0; i<n; i++){
    func_aset(f,i,func_var1(i,1));
  }
  return f;
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: list real array size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `0`, `c`.
 @code{.c}
 int result = func_list_real_array_size(f);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), func_in_real(), func_is_rvec()
 @else
 @brief 数式処理のリスト・多倍長実数・array・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `0`, `c`。
 @code{.c}
 int result = func_list_real_array_size(f);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), func_in_real(), func_is_rvec()
 @endif
 */
int func_list_real_array_size(func_t *f)
{
  int i,c;
  func_t *g=NULL;
  if(f==NULL || !func_is_list(f)){ FUNC_ERROR_ARG1("func_list_real_array_size",f); }
  if(func_asize(f)<=0){ return 0; }
  g=func_aget(f,0);
  if     (func_in_real(g)){ c=1; }
  else if(func_is_rvec(g)){ c=func_rvec_size(g); }
  else if(func_is_list(g) && func_list_real_array_size(g)==1){ c=func_asize(g); }
  else                    { c=0; }
  for(i=1; i<func_asize(f); i++){
    g=func_aget(f,i);
    if     (func_in_real(g) && c==1){}
    else if(func_is_rvec(g) && func_rvec_size(g)==c){}
    else if(func_is_list(g) && func_list_real_array_size(g)==1 && func_asize(g)==c){}
    else{ return 0; }
  }
  return c;
}

/**
 @if en
 @brief Symbolic expressions: list complex array size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `0`, `c`.
 @code{.c}
 int result = func_list_complex_array_size(f);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), func_in_complex(), func_is_rvec()
 @else
 @brief 数式処理のリスト・多倍長複素数・array・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `0`, `c`。
 @code{.c}
 int result = func_list_complex_array_size(f);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), func_in_complex(), func_is_rvec()
 @endif
 */
int func_list_complex_array_size(func_t *f)
{
  int i,c;
  func_t *g=NULL;
  if(f==NULL || !func_is_list(f)){ FUNC_ERROR_ARG1("func_list_complex_array_size",f); }
  if(func_asize(f)<=0){ return 0; }
  g=func_aget(f,0);
  if     (func_in_complex(g)){ c=1; }
  else if(func_is_rvec(g))   { c=func_rvec_size(g); }
  else if(func_is_cvec(g))   { c=func_cvec_size(g); }
  else if(func_is_list(g) && func_list_complex_array_size(g)==1){ c=func_asize(g); }
  else                       { c=0; }
  for(i=1; i<func_asize(f); i++){
    g=func_aget(f,i);
    if     (func_in_complex(g) && c==1){}
    else if(func_is_rvec(g) && func_rvec_size(g)==c){}
    else if(func_is_cvec(g) && func_cvec_size(g)==c){}
    else if(func_is_list(g) && func_list_complex_array_size(g)==1 && func_asize(g)==c){}
    else{ return 0; }
  }
  return c;
}

////////////////////////////////////////////////////


/**
 @if en
 @brief Evaluate or simplify list.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`.
 @code{.c}
 func_t * result = func_list_eval(g);
 @endcode
 @see func_a_has_op(), func_list_real_array_size(), func_rvec(), func_asize(), func_rvec_set()
 @else
 @brief リストを評価・簡約。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_list_eval(g);
 @endcode
 @see func_a_has_op(), func_list_real_array_size(), func_rvec(), func_asize(), func_rvec_set()
 @endif
 */
func_t *func_list_eval(func_t *g)
{
  int i,k;
  func_t *f=NULL;
  if(func_a_has_op(g,func_is_real) || func_a_has_op(g,func_is_rvec)){
    k=func_list_real_array_size(g);
    if(k==1){
      f=func_rvec(func_asize(g));
      for(i=0; i<func_asize(g); i++){ func_rvec_set(f,i,func_aget(g,i)); }
    }else if(k>1){
      f=func_rmat(func_asize(g),k);
      for(i=0; i<func_asize(g); i++){ func_rmat_set_row(f,i,func_aget(g,i)); }
    }
  }
  if(f==NULL && (func_a_has_op(g,func_is_complex) || func_a_has_op(g,func_is_cvec))){
    k=func_list_complex_array_size(g);
    if(k==1){
      f=func_cvec(func_asize(g));
      for(i=0; i<func_asize(g); i++){ func_cvec_set(f,i,func_aget(g,i)); }
    }else if(k>1){
      f=func_cmat(func_asize(g),k);
      for(i=0; i<func_asize(g); i++){ func_cmat_set_row(f,i,func_aget(g,i)); }
    }
  }
  if(f==NULL){ f=FR(g); }
  g=func_del(g);
  return f;
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: list zeros.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_list_zeros(n);
 @endcode
 @see func_list(), func_aset(), func_zero()
 @else
 @brief 数式処理のリスト・ゼロ列。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_list_zeros(n);
 @endcode
 @see func_list(), func_aset(), func_zero()
 @endif
 */
func_t *func_list_zeros(int n)
{
  int i;
  func_t *f=NULL;
  f=func_list(n);
  for(i=0; i<n; i++){ func_aset(f,i,func_zero()); }
  return f;
}

/**
 @if en
 @brief Symbolic expressions: list zeros2.
 @param[in] m First dimension.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_list_zeros2(m, n);
 @endcode
 @see func_list(), func_aset(), func_list_zeros()
 @else
 @brief 数式処理のリスト・ゼロ行列。
 @param[in] m 第1次元。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_list_zeros2(m, n);
 @endcode
 @see func_list(), func_aset(), func_list_zeros()
 @endif
 */
func_t *func_list_zeros2(int m, int n)
{
  int i;
  func_t *f=NULL;
  f=func_list(m);
  for(i=0; i<m; i++){ func_aset(f,i,func_list_zeros(n)); }
  return f;
}

///////////////////////////////////////////////

static char *__func_list="@L";

///////////////////////////////////////////////

/**
 @if en
 @brief Test for list.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_list)`.
 @code{.c}
 int result = func_is_list(f);
 @endcode
 @see func_list.c
 @else
 @brief リストかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_list)`。
 @code{.c}
 int result = func_is_list(f);
 @endcode
 @see func_list.c
 @endif
 */
int func_is_list(func_t *f)
{
  return func_is(f,__func_list);
}

/**
 @if en
 @brief Symbolic expressions: list.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_list(n);
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 数式処理のリスト。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_list(n);
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_list(int n)
{
  func_t *f=NULL;
  f=func_new(__func_list);
  func_a_resize(f,n);
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for list.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_LIST`, `amax = FUNC_NOLIMIT`, `eval = func_list_eval`, `print = func_list_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_list_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief list の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_LIST`, `amax = FUNC_NOLIMIT`, `eval = func_list_eval`, `print = func_list_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_list_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_list_new(void)
{
  func_t *f=func_builtin_new(__func_list);
  func_builtin_p(f)->order=FUNC_ORDER_LIST;
  func_builtin_p(f)->amax=FUNC_NOLIMIT;
  func_builtin_p(f)->eval=func_list_eval;
  func_builtin_p(f)->print=func_list_print;
  return f;
}

////////////////////////////////////////////////////////////////////////

//１変数多項式を見つける 式出力
/**
 @if en
 @brief Symbolic expressions: list find var1n.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `a`.
 @code{.c}
 func_t * result = func_list_find_var1n(f);
 @endcode
 @see func_is_poly_list(), func_asize(), func_poly_var1n(), func_del()
 @else
 @brief 数式処理のリスト・検索・単一変数番号。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `a`。
 @code{.c}
 func_t * result = func_list_find_var1n(f);
 @endcode
 @see func_is_poly_list(), func_asize(), func_poly_var1n(), func_del()
 @endif
 */
func_t *func_list_find_var1n(func_t *f)
{
  int i;
  func_t *a=NULL;
  if(func_is_poly_list(f)){
    for(i=0;i<func_asize(f);i++){
      if(func_poly_var1n(f->a[i]) != -1){
	a=FR(f->a[i]);
      }
    }
  }
  f=func_del(f);
  return a;
}

/**
 @if en
 @brief Symbolic expressions: list degree max.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `a`, `0`.
 @code{.c}
 int result = func_list_degree_max(f);
 @endcode
 @see func_is_poly_list(), func_poly_degree_max(), func_asize()
 @else
 @brief 数式処理のリスト・次数・最大。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `a`, `0`。
 @code{.c}
 int result = func_list_degree_max(f);
 @endcode
 @see func_is_poly_list(), func_poly_degree_max(), func_asize()
 @endif
 */
int func_list_degree_max(func_t *f)
{
  int a,b,i;
  if(func_is_poly_list(f)){
    a=func_poly_degree_max(f->a[0]);
    for(i=1; i<func_asize(f); i++){
      b=func_poly_degree_max(f->a[i]);
      if(a<b) a=b;
    }
    return a;
  }
  return 0;
}

////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: list concat.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `a`.
 @code{.c}
 func_t * result = func_list_concat(f, g);
 @endcode
 @see func_is_list(), func_asize(), func_list(), func_aset(), func_del()
 @else
 @brief 数式処理のリスト・連結。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `a`。
 @code{.c}
 func_t * result = func_list_concat(f, g);
 @endcode
 @see func_is_list(), func_asize(), func_list(), func_aset(), func_del()
 @endif
 */
func_t *func_list_concat(func_t *f, func_t *g)
{
  int i,k;
  func_t *a=NULL;
  k=0;
  if(func_is_list(f)){ k+=func_asize(f); }else{ k+=1; }
  if(func_is_list(g)){ k+=func_asize(g); }else{ k+=1; }
  a=func_list(k);
  k=0;
  if(func_is_list(f)){
    for(i=0; i<func_asize(f); i++){ func_aset(a,k++,FR(f->a[i])); }
  }else{
    func_aset(a,k++,FR(f));
  }
  if(func_is_list(g)){
    for(i=0; i<func_asize(g); i++){ func_aset(a,k++,FR(g->a[i])); }
  }else{
    func_aset(a,k++,FR(g));
  }
  f=func_del(f);
  g=func_del(g);
  return a;
}

////////////////////////////////////////////////////////////////////////
 
/**
 @if en
 @brief Symbolic expressions: list sol convert tree.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `a`.
 @code{.c}
 func_t * result = func_list_sol_convert_tree(f);
 @endcode
 @see func_list(), func_asize(), func_list_concat(), func_a_append(), func_del()
 @else
 @brief 数式処理のリスト・解・変換・木構造。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `a`。
 @code{.c}
 func_t * result = func_list_sol_convert_tree(f);
 @endcode
 @see func_list(), func_asize(), func_list_concat(), func_a_append(), func_del()
 @endif
 */
func_t *func_list_sol_convert_tree(func_t *f)
{
  int i,j,k;
  func_t *a=NULL,*b=NULL,*c=NULL,*g=NULL,*h=NULL;
  if(f!=NULL){
    a=func_list(0);
    for(i=0; i<func_asize(f); i++){
      g=FR(f->a[i]->a[2]);
      if(g!=NULL){
	for(j=0; j<func_asize(g); j++){
	  h=FR(g->a[j]->a[2]);
	  if(h!=NULL){
	    b=func_list_sol_convert_tree(FR(g));
	    for(k=0; k<func_asize(b); k++){
	      c=func_list(2);
	      c->a[0]=func_list_concat(FR(b->a[k]->a[0]),FR(f->a[i]->a[0]) );
	      c->a[1]=func_list_concat(FR(b->a[k]->a[1]),FR(f->a[i]->a[1]) );
	      func_a_append(a,FR(c));
	      c=func_del(c);
	    }
	    b=func_del(b);
	    h=func_del(h);
	    break;
	  }else{
	    b=func_list(2);
	    b->a[0]=func_list_concat(FR(g->a[j]->a[0]),FR(f->a[i]->a[0]));
	    b->a[1]=func_list_concat(FR(g->a[j]->a[1]),FR(f->a[i]->a[1]));
	    func_a_append(a,FR(b));
	    b=func_del(b); 
	  }
	  h=func_del(h);
	}
      }
      g=func_del(g);
    }
  }
  f=func_del(f);
  b=func_del(b);
  c=func_del(c);
  g=func_del(g);
  h=func_del(h);
  return a;
}

//EOF
