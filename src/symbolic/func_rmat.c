/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_cmat.h"

#define FR(F) func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print rmat.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_print_rmat(f);
 @endcode
 @see func_rmat_rows(), func_rmat_cols(), mpfr_printf(), func_rmat_at()
 @else
 @brief 数式処理の表示・実行列。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_print_rmat(f);
 @endcode
 @see func_rmat_rows(), func_rmat_cols(), mpfr_printf(), func_rmat_at()
 @endif
 */
void func_print_rmat(func_t *f)
{
  int i,j;
  //printf("real[");
  printf("[");
  for(i=0; i<func_rmat_rows(f); i++){
    for(j=0; j<func_rmat_cols(f); j++){
      mpfr_printf("%.5Rg",func_rmat_at(f,i,j));
      if(j<(func_rmat_cols(f))-1) printf(" ");
    }
    if(i<(func_rmat_rows(f))-1) printf("; ");
  }
  printf("]");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Construct rmat p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_rmat_p_new(f);
 @endcode
 @see func_rmat_p_del()
 @else
 @brief 実行列・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_rmat_p_new(f);
 @endcode
 @see func_rmat_p_del()
 @endif
 */
void func_rmat_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_rmat_p_del(f); }
  f->ptype=FUNC_P_RMAT;
  f->p.mem=malloc(sizeof(func_rmat_struct));
  f->p.rmat->LD=0;
  f->p.rmat->m=0;
  f->p.rmat->n=0;
  f->p.rmat->A=NULL;
}

/**
 @if en
 @brief Symbolic expressions: rmat p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rmat_p_del(f);
 @endcode
 @see func_ptype(), rmat_free()
 @else
 @brief 数式処理の実行列・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rmat_p_del(f);
 @endcode
 @see func_ptype(), rmat_free()
 @endif
 */
void func_rmat_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_RMAT){ FUNC_ERROR_ARG1("func_rmat_p_del",f); }
  if(f->p.rmat!=NULL){
    f->p.rmat->A=rmat_free(f->p.rmat->LD,f->p.rmat->n,f->p.rmat->A);
    free(f->p.rmat);
    f->p.rmat=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: rmat p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rmat_p_clone(f, g);
 @endcode
 @see func_ptype(), func_rmat_p_del(), rmat_allocate_clone()
 @else
 @brief 数式処理の実行列・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rmat_p_clone(f, g);
 @endcode
 @see func_ptype(), func_rmat_p_del(), rmat_allocate_clone()
 @endif
 */
void func_rmat_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_RMAT){ FUNC_ERROR_ARG2("func_rmat_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_rmat_p_del(f); }
  f->ptype=FUNC_P_RMAT;
  f->p.mem=malloc(sizeof(func_rmat_struct));
  f->p.rmat->LD=g->p.rmat->LD;
  f->p.rmat->m=g->p.rmat->m;
  f->p.rmat->n=g->p.rmat->n;
  f->p.rmat->A=rmat_allocate_clone(g->p.rmat->LD,g->p.rmat->n,g->p.rmat->A);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rmat p resize.
 @param[in,out] f Expression to update.
 @param[in] m First dimension.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rmat_p_resize(f, m, n);
 @endcode
 @see func_ptype(), func_rmat_p_new(), rmat_free(), rmat_allocate()
 @else
 @brief 数式処理の実行列・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] m 第1次元。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rmat_p_resize(f, m, n);
 @endcode
 @see func_ptype(), func_rmat_p_new(), rmat_free(), rmat_allocate()
 @endif
 */
void func_rmat_p_resize(func_t *f, int m, int n)
{
  if(func_ptype(f)!=FUNC_P_RMAT){ FUNC_ERROR_ARG1("func_rmat_p_resize",f); }
  if(f->p.rmat==NULL){ func_rmat_p_new(f); }
  if(m>0 && n>0){
    f->p.rmat->A=rmat_free(f->p.rmat->LD,f->p.rmat->n,f->p.rmat->A);
    f->p.rmat->LD=m;
    f->p.rmat->m=m;
    f->p.rmat->n=n;
    f->p.rmat->A=rmat_allocate(m,n);
  }
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rmat.
 @param[in] m First dimension.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_rmat(m, n);
 @endcode
 @see func_new(), func_rmat_p_resize()
 @else
 @brief 数式処理の実行列。
 @param[in] m 第1次元。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_rmat(m, n);
 @endcode
 @see func_new(), func_rmat_p_resize()
 @endif
 */
func_t *func_rmat(int m, int n)
{
  func_t *f=NULL;
  f=func_new("rmat");
  func_rmat_p_resize(f,m,n);
  return f;
}

/**
 @if en
 @brief Compare rmat operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_rmat_cmp(f, g);
 @endcode
 @see func_is()
 @else
 @brief 実行列を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_rmat_cmp(f, g);
 @endcode
 @see func_is()
 @endif
 */
int func_rmat_cmp(func_t *f, func_t *g)
{
  if(!func_is(f,"rmat") || !func_is(g,"rmat")){ FUNC_ERROR_ARG2("func_rmat_cmp",f,g); }
  return rmat_cmp(f->p.rmat->m,f->p.rmat->n,f->p.rmat->A,f->p.rmat->LD,
		  g->p.rmat->m,g->p.rmat->n,g->p.rmat->A,g->p.rmat->LD);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rmat rows.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rmat->m`.
 @code{.c}
 int result = func_rmat_rows(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実行列・行数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rmat->m`。
 @code{.c}
 int result = func_rmat_rows(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_rmat_rows(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("func_rmat_rows",f); }
  return f->p.rmat->m;
}

/**
 @if en
 @brief Symbolic expressions: rmat cols.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rmat->n`.
 @code{.c}
 int result = func_rmat_cols(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実行列・列数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rmat->n`。
 @code{.c}
 int result = func_rmat_cols(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_rmat_cols(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("func_rmat_cols",f); }
  return f->p.rmat->n;
}

/**
 @if en
 @brief Symbolic expressions: rmat ld.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rmat->LD`.
 @code{.c}
 int result = func_rmat_ld(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実行列・列間隔。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rmat->LD`。
 @code{.c}
 int result = func_rmat_ld(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_rmat_ld(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("func_rmat_ld",f); }
  return f->p.rmat->LD;
}

/**
 @if en
 @brief Symbolic expressions: rmat at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `MAT(f->p.rmat->A,i,j,f->p.rmat->LD)`.
 @code{.c}
 rmulti * result = func_rmat_at(f, i, j);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実行列・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `MAT(f->p.rmat->A,i,j,f->p.rmat->LD)`。
 @code{.c}
 rmulti * result = func_rmat_at(f, i, j);
 @endcode
 @see func_ptype()
 @endif
 */
rmulti *func_rmat_at(func_t *f, int i, int j)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL || f->p.rmat->A==NULL || i<0 || j<0 || i>=f->p.rmat->m || j>=f->p.rmat->n){ FUNC_ERROR_ARG1("func_rmat_at",f); }
  return MAT(f->p.rmat->A,i,j,f->p.rmat->LD);
}

/**
 @if en
 @brief Access the rmat payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rmat->A`.
 @code{.c}
 rmulti ** result = func_rmat_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 実行列の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rmat->A`。
 @code{.c}
 rmulti ** result = func_rmat_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
rmulti **func_rmat_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("func_rmat_p",f); }
  return f->p.rmat->A;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rmat set row.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_rmat_set_row(f, i, g);
 @endcode
 @see func_ptype(), func_rmat_rows(), func_evalf(), func_is_real(), func_rmat_cols()
 @else
 @brief 数式処理の実行列・設定・行。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_rmat_set_row(f, i, g);
 @endcode
 @see func_ptype(), func_rmat_rows(), func_evalf(), func_is_real(), func_rmat_cols()
 @endif
 */
void func_rmat_set_row(func_t *f, int i, func_t *g)
{
  int j;
  func_t *a=NULL;
  if(f==NULL || func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL || i<0 || i>=func_rmat_rows(f)){ FUNC_ERROR_ARG2("func_rmat_set_row",f,g); }
  a=func_evalf(FR(g));
  if(func_is_real(a)){
    if(func_rmat_cols(f)==1){ rset_r(func_rmat_at(f,i,0),func_real_p(a)); }
    else{ FUNC_ERROR_ARG2("func_rmat_set_row",f,g); }
  }else if(func_is(a,"rvec")){
    if(func_rmat_cols(f)==func_rvec_size(a)){
      for(j=0; j<func_rmat_cols(f); j++){ rset_r(MAT(func_rmat_p(f),i,j,func_rmat_ld(f)),func_rvec_at(a,j)); }
    }else{ FUNC_ERROR_ARG2("func_rmat_set_row",f,g); }
  }else{ FUNC_ERROR_ARG2("func_rmat_set_row",f,g); }
  a=func_del(a);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rmat get cmat.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_rmat_get_cmat(g);
 @endcode
 @see func_is(), func_cmat(), func_rmat_rows(), func_rmat_cols(), cmat_copy_rmat()
 @else
 @brief 数式処理の実行列・取得・複素行列。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_rmat_get_cmat(g);
 @endcode
 @see func_is(), func_cmat(), func_rmat_rows(), func_rmat_cols(), cmat_copy_rmat()
 @endif
 */
func_t *func_rmat_get_cmat(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL || !func_is(g,"rmat")){ FUNC_ERROR_ARG1("func_rmat_get_cmat",g); }
  f=func_cmat(func_rmat_rows(g),func_rmat_cols(g));
  cmat_copy_rmat(func_cmat_rows(f),func_cmat_cols(f),func_cmat_p(f),func_cmat_ld(f),func_rmat_p(g),func_rmat_ld(g));
  return f;
}

//EOF
