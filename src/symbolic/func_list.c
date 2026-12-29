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

#define FR(F)      libis_func_retain(F)
#define FGET_SP(f) (libis_func_get_split_part(f))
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
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_list_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split_mask()
 @else
 @brief リストの構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_list_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split_mask()
 @endif
 */
func_t *libis_func_list_script(func_t *f)
{
  int i,j;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^{%m+}$",BLK0,BLK1)){
      a=libis_strings_split_mask(libis_func_strings_at(f,0),BLK0,BLK1,SPC);
      if(libis_strings_size(a)==1){
	b=libis_strings_split(libis_strings_at(a,0),",",BLK0,BLK1,SPC);
	g=libis_func_list(libis_strings_size(b));
	for(i=0; i<libis_func_asize(g); i++){
	  libis_func_aset(g,i,libis_func_script(libis_strings_at(b,i)));
	}
      }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^[%m+]$",BLK0,BLK1)){
      a=libis_strings_split_mask(libis_func_strings_at(f,0),N0,N1,SPC);
      if(libis_strings_size(a)==1){
	libis_strings_item_replace(a,0,libis_strings_split(libis_strings_at(a,0),";",N0,N1,SPC));
	if(libis_strings_size(a)==1){
	  b=libis_strings_split(libis_strings_at(a,0),", ",BLK0,BLK1,SPC);
	  g=libis_func_list(libis_strings_size(b));
	  for(i=0; i<libis_func_asize(g); i++){
	    libis_func_aset(g,i,libis_func_script(libis_strings_at(b,i)));
	  }
	}else if(libis_strings_size(a)>1){
	  g=libis_func_list(libis_strings_size(a));
	  for(i=0; i<libis_strings_size(a); i++){
	    b=libis_strings_del(b);
            b=libis_strings_split(libis_strings_at(a,i),", ",BLK0,BLK1,SPC);
	    libis_func_aset(g,i,libis_func_list(libis_strings_size(b)));
	    for(j=0; j<libis_strings_size(b); j++){
	      libis_func_aset(libis_func_aget(g,i),j,libis_func_script(libis_strings_at(b,j)));
	    }
	  }
	}
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  b=libis_strings_del(b);
  return g;
}


////////////////////////////////////////////////////

/**
 @if en
 @brief Print the list representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_list_print(f);
 @endcode
 @see libis_func_asize(), libis_func_print(), libis_func_aget()
 @else
 @brief リストを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_list_print(f);
 @endcode
 @see libis_func_asize(), libis_func_print(), libis_func_aget()
 @endif
 */
void libis_func_list_print(func_t *f)
{
  int i;
  printf("{");
  for(i=0; i<libis_func_asize(f); i++){
    libis_func_print(libis_func_aget(f,i));
    if(i<(libis_func_asize(f))-1) printf(", ");
  }
  printf("}");
}

////////////////////////////////////////////////////

/**
 @if en
 @brief List variables numbered 0 through n−1 with exponent one.
 @param[in] n Number of elements in the list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_var1_list(n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_var1()
 @else
 @brief 番号 0 から n−1 の変数を指数 1 で並べたリストを作る。
 @param[in] n リストの要素数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_var1_list(n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_var1()
 @endif
 */
func_t *libis_func_var1_list(int n)
{
  int i=0;
  func_t *f=NULL;
  f=libis_func_list(n);
  for(i=0; i<n; i++){
    libis_func_aset(f,i,libis_func_var1(i,1));
  }
  return f;
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Return the common entry width. Scalars have width one. Return zero for an empty list or inconsistent widths.
 @param[in] f Expression node f.
 @return Common width of compatible real scalars, vectors and nested rows. Zero for incompatible entries.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_list_real_array_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_func_in_real(), libis_func_is_rvec()
 @else
 @brief 各要素の共通の幅を返す。スカラーは幅 1。空または幅が不一致なら 0。
 @param[in] f 式ノード f。
 @return 対応する実スカラー、ベクトル、入れ子の行の共通の幅。互換性がない場合は 0。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_list_real_array_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_func_in_real(), libis_func_is_rvec()
 @endif
 */
int libis_func_list_real_array_size(func_t *f)
{
  int i,c;
  func_t *g=NULL;
  if(f==NULL || !libis_func_is_list(f)){ FUNC_ERROR_ARG1("libis_func_list_real_array_size",f); }
  if(libis_func_asize(f)<=0){ return 0; }
  g=libis_func_aget(f,0);
  if     (libis_func_in_real(g)){ c=1; }
  else if(libis_func_is_rvec(g)){ c=libis_func_rvec_size(g); }
  else if(libis_func_is_list(g) && libis_func_list_real_array_size(g)==1){ c=libis_func_asize(g); }
  else                    { c=0; }
  for(i=1; i<libis_func_asize(f); i++){
    g=libis_func_aget(f,i);
    if     (libis_func_in_real(g) && c==1){}
    else if(libis_func_is_rvec(g) && libis_func_rvec_size(g)==c){}
    else if(libis_func_is_list(g) && libis_func_list_real_array_size(g)==1 && libis_func_asize(g)==c){}
    else{ return 0; }
  }
  return c;
}

/**
 @if en
 @brief Return the common entry width. Scalars have width one. Return zero for an empty list or inconsistent widths.
 @param[in] f Expression node f.
 @return Common width of compatible real or complex scalars, vectors and nested rows. Zero for incompatible entries.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_list_complex_array_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_func_in_complex(), libis_func_is_rvec()
 @else
 @brief 各要素の共通の幅を返す。スカラーは幅 1。空または幅が不一致なら 0。
 @param[in] f 式ノード f。
 @return 対応する実または複素スカラー、ベクトル、入れ子の行の共通の幅。互換性がない場合は 0。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_list_complex_array_size(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_func_in_complex(), libis_func_is_rvec()
 @endif
 */
int libis_func_list_complex_array_size(func_t *f)
{
  int i,c;
  func_t *g=NULL;
  if(f==NULL || !libis_func_is_list(f)){ FUNC_ERROR_ARG1("libis_func_list_complex_array_size",f); }
  if(libis_func_asize(f)<=0){ return 0; }
  g=libis_func_aget(f,0);
  if     (libis_func_in_complex(g)){ c=1; }
  else if(libis_func_is_rvec(g))   { c=libis_func_rvec_size(g); }
  else if(libis_func_is_cvec(g))   { c=libis_func_cvec_size(g); }
  else if(libis_func_is_list(g) && libis_func_list_complex_array_size(g)==1){ c=libis_func_asize(g); }
  else                       { c=0; }
  for(i=1; i<libis_func_asize(f); i++){
    g=libis_func_aget(f,i);
    if     (libis_func_in_complex(g) && c==1){}
    else if(libis_func_is_rvec(g) && libis_func_rvec_size(g)==c){}
    else if(libis_func_is_cvec(g) && libis_func_cvec_size(g)==c){}
    else if(libis_func_is_list(g) && libis_func_list_complex_array_size(g)==1 && libis_func_asize(g)==c){}
    else{ return 0; }
  }
  return c;
}

////////////////////////////////////////////////////


/**
 @if en
 @brief Convert eligible numeric lists to vectors for width one and matrices for larger widths. Otherwise return g unchanged.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_list_eval(g);
 @endcode
 @see libis_func_a_has_op(), libis_func_list_real_array_size(), libis_func_rvec(), libis_func_asize(), libis_func_rvec_set()
 @else
 @brief 変換可能な数値リストを幅 1 ならベクトル、幅 2 以上なら行列にする。それ以外は g をそのまま返す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_list_eval(g);
 @endcode
 @see libis_func_a_has_op(), libis_func_list_real_array_size(), libis_func_rvec(), libis_func_asize(), libis_func_rvec_set()
 @endif
 */
func_t *libis_func_list_eval(func_t *g)
{
  int i,k;
  func_t *f=NULL;
  if(libis_func_a_has_op(g,libis_func_is_real) || libis_func_a_has_op(g,libis_func_is_rvec)){
    k=libis_func_list_real_array_size(g);
    if(k==1){
      f=libis_func_rvec(libis_func_asize(g));
      for(i=0; i<libis_func_asize(g); i++){ libis_func_rvec_set(f,i,libis_func_aget(g,i)); }
    }else if(k>1){
      f=libis_func_rmat(libis_func_asize(g),k);
      for(i=0; i<libis_func_asize(g); i++){ libis_func_rmat_set_row(f,i,libis_func_aget(g,i)); }
    }
  }
  if(f==NULL && (libis_func_a_has_op(g,libis_func_is_complex) || libis_func_a_has_op(g,libis_func_is_cvec))){
    k=libis_func_list_complex_array_size(g);
    if(k==1){
      f=libis_func_cvec(libis_func_asize(g));
      for(i=0; i<libis_func_asize(g); i++){ libis_func_cvec_set(f,i,libis_func_aget(g,i)); }
    }else if(k>1){
      f=libis_func_cmat(libis_func_asize(g),k);
      for(i=0; i<libis_func_asize(g); i++){ libis_func_cmat_set_row(f,i,libis_func_aget(g,i)); }
    }
  }
  if(f==NULL){ f=FR(g); }
  g=libis_func_del(g);
  return f;
}

////////////////////////////////////////////////////

/**
 @if en
 @brief Construct a list of n zeros.
 @param[in] n Number of elements in the list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_list_zeros(n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_zero()
 @else
 @brief 零を n 個並べたリストを作る。
 @param[in] n リストの要素数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_list_zeros(n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_zero()
 @endif
 */
func_t *libis_func_list_zeros(int n)
{
  int i;
  func_t *f=NULL;
  f=libis_func_list(n);
  for(i=0; i<n; i++){ libis_func_aset(f,i,libis_func_zero()); }
  return f;
}

/**
 @if en
 @brief Construct m rows of n zeros each.
 @param[in] m Row count.
 @param[in] n Number of entries per row.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_list_zeros2(m, n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_list_zeros()
 @else
 @brief 零を n 個並べた行を m 行持つリストを作る。
 @param[in] m 行数。
 @param[in] n 各行の要素数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_list_zeros2(m, n);
 @endcode
 @see libis_func_list(), libis_func_aset(), libis_func_list_zeros()
 @endif
 */
func_t *libis_func_list_zeros2(int m, int n)
{
  int i;
  func_t *f=NULL;
  f=libis_func_list(m);
  for(i=0; i<m; i++){ libis_func_aset(f,i,libis_func_list_zeros(n)); }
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
 @code{.c}
 int result = libis_func_is_list(f);
 @endcode
 @see func_list.c
 @else
 @brief リストかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_list(f);
 @endcode
 @see func_list.c
 @endif
 */
int libis_func_is_list(func_t *f)
{
  return libis_func_is(f,__func_list);
}

/**
 @if en
 @brief Create a list with n empty slots.
 @param[in] n Number of elements in the list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_list(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 空の格納位置を n 個持つリストを作る。
 @param[in] n リストの要素数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_list(n);
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_list(int n)
{
  func_t *f=NULL;
  f=libis_func_new(__func_list);
  libis_func_a_resize(f,n);
  return f;
}

/**
 @if en
 @brief Build the operator descriptor for list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_LIST`, `amax = FUNC_NOLIMIT`, `eval = libis_func_list_eval`, `print = libis_func_list_print`.
 @code{.c}
 func_t * result = libis_func_op_list_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief list の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_LIST`, `amax = FUNC_NOLIMIT`, `eval = libis_func_list_eval`, `print = libis_func_list_print`。
 @code{.c}
 func_t * result = libis_func_op_list_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_list_new(void)
{
  func_t *f=libis_func_builtin_new(__func_list);
  libis_func_builtin_p(f)->order=FUNC_ORDER_LIST;
  libis_func_builtin_p(f)->amax=FUNC_NOLIMIT;
  libis_func_builtin_p(f)->eval=libis_func_list_eval;
  libis_func_builtin_p(f)->print=libis_func_list_print;
  return f;
}

////////////////////////////////////////////////////////////////////////

//１変数多項式を見つける 式出力
/**
 @if en
 @brief Consume the input reference and return the last polynomial for which libis_func_poly_var1n is not −1, or NULL if none matches.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_list_find_last_var1n(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_asize(), libis_func_poly_var1n(), libis_func_del()
 @else
 @brief 多項式リスト中、libis_func_poly_var1n が −1 以外となる最後の式を返す。該当なしは NULL。入力参照を消費する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_list_find_last_var1n(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_asize(), libis_func_poly_var1n(), libis_func_del()
 @endif
 */
func_t *libis_func_list_find_last_var1n(func_t *f)
{
  int i;
  func_t *a=NULL;
  if(libis_func_is_poly_list(f) && libis_func_asize(f)>0){
    for(i=0;i<libis_func_asize(f);i++){
      if(libis_func_poly_var1n(f->a[i]) != -1){
	a=libis_func_del(a);
        a=FR(f->a[i]);
      }
    }
  }
  f=libis_func_del(f);
  return a;
}

/**
 @if en
 @brief Return the maximum degree in a list of polynomials.
 @param[in] f Expression node f.
 @return Maximum degree, or zero for an empty list or an input other than a polynomial list.
 @code{.c}
 int result = libis_func_list_degree_max(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_poly_degree_max(), libis_func_asize()
 @else
 @brief 多項式リストの次数の最大値を返す。
 @param[in] f 式ノード f。
 @return 次数の最大値。空リストまたは多項式リストでない入力なら 0。
 @code{.c}
 int result = libis_func_list_degree_max(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_poly_degree_max(), libis_func_asize()
 @endif
 */
int libis_func_list_degree_max(func_t *f)
{
  int a,b,i;
  if(libis_func_is_poly_list(f) && libis_func_asize(f)>0){
    a=libis_func_poly_degree_max(f->a[0]);
    for(i=1; i<libis_func_asize(f); i++){
      b=libis_func_poly_degree_max(f->a[i]);
      if(a<b) a=b;
    }
    return a;
  }
  return 0;
}

////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Concatenate f and g in order, treating each non-list operand as a single entry.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_list_concat(f, g);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_list(), libis_func_aset(), libis_func_del()
 @else
 @brief f、g の順に連結する。リスト以外は一つの要素として扱う。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_list_concat(f, g);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_list(), libis_func_aset(), libis_func_del()
 @endif
 */
func_t *libis_func_list_concat(func_t *f, func_t *g)
{
  int i,k;
  func_t *a=NULL;
  k=0;
  if(libis_func_is_list(f)){ k+=libis_func_asize(f); }else{ k+=1; }
  if(libis_func_is_list(g)){ k+=libis_func_asize(g); }else{ k+=1; }
  a=libis_func_list(k);
  k=0;
  if(libis_func_is_list(f)){
    for(i=0; i<libis_func_asize(f); i++){ libis_func_aset(a,k++,FR(f->a[i])); }
  }else{
    libis_func_aset(a,k++,FR(f));
  }
  if(libis_func_is_list(g)){
    for(i=0; i<libis_func_asize(g); i++){ libis_func_aset(a,k++,FR(g->a[i])); }
  }else{
    libis_func_aset(a,k++,FR(g));
  }
  f=libis_func_del(f);
  g=libis_func_del(g);
  return a;
}

////////////////////////////////////////////////////////////////////////
 
/**
 @if en
 @brief Convert a solution tree to lists of variables and values.
 @param[in] f Transfer the list of (variable, value, children) triples. NULL children denote a leaf.
 @return One pair of variable and value lists per path, ordered from leaf to root. NULL for NULL input. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_list_sol_convert_tree(f);
 @endcode
 @see libis_func_list(), libis_func_asize(), libis_func_list_concat(), libis_func_a_append(), libis_func_del()
 @else
 @brief 解の木構造を変数と値のリストに変換する。
 @param[in] f 変数、値、子のリストの 3 項からなる節点のリストを渡し、所有権を移す。子が NULL なら葉。
 @return 各経路について葉から根の順に変数と値を並べたリストの対を返す。入力が NULL なら NULL。使用後は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_list_sol_convert_tree(f);
 @endcode
 @see libis_func_list(), libis_func_asize(), libis_func_list_concat(), libis_func_a_append(), libis_func_del()
 @endif
 */
func_t *libis_func_list_sol_convert_tree(func_t *f)
{
  if(f==NULL) return NULL;
  func_t *paths=libis_func_list(0);
  for(int i=0; i<libis_func_asize(f); i++){
    func_t *node=libis_func_aget(f,i);
    func_t *children=libis_func_aget(node,2);
    if(children==NULL){
      func_t *pair=libis_func_list(2);
      for(int j=0; j<2; j++){
        pair->a[j]=libis_func_list(1);
        pair->a[j]->a[0]=FR(node->a[j]);
      }
      libis_func_a_append(paths,pair);
    }else{
      func_t *subpaths=libis_func_list_sol_convert_tree(FR(children));
      for(int k=0; k<libis_func_asize(subpaths); k++){
        func_t *pair=libis_func_aget(subpaths,k);
        for(int j=0; j<2; j++){
          libis_func_a_append(pair->a[j],FR(node->a[j]));
        }
        libis_func_a_append(paths,FR(pair));
      }
      libis_func_del(subpaths);
    }
  }
  libis_func_del(f);
  return paths;
}

//EOF
