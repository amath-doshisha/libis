/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"

#define FR(F) func_retain(F)

///////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print rvec.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_print_rvec(f);
 @endcode
 @see func_rvec_size(), mpfr_printf(), func_rvec_at()
 @else
 @brief 数式処理の表示・実ベクトル。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_print_rvec(f);
 @endcode
 @see func_rvec_size(), mpfr_printf(), func_rvec_at()
 @endif
 */
void func_print_rvec(func_t *f)
{
  int i;
  //printf("real[");
  printf("[");
  for(i=0; i<func_rvec_size(f); i++){
    mpfr_printf("%.5Rg",func_rvec_at(f,i));
    if(i<(func_rvec_size(f))-1) printf(" ");
  }
  printf("]");
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Construct rvec p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_rvec_p_new(f);
 @endcode
 @see func_rvec_p_del()
 @else
 @brief 実ベクトル・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_rvec_p_new(f);
 @endcode
 @see func_rvec_p_del()
 @endif
 */
void func_rvec_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_rvec_p_del(f); }
  f->ptype=FUNC_P_RVEC;
  f->p.mem=malloc(sizeof(func_rvec_struct));
  f->p.rvec->n=0;
  f->p.rvec->x=NULL;
}

/**
 @if en
 @brief Symbolic expressions: rvec p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rvec_p_del(f);
 @endcode
 @see func_ptype(), rvec_free(), func_rvec_size()
 @else
 @brief 数式処理の実ベクトル・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rvec_p_del(f);
 @endcode
 @see func_ptype(), rvec_free(), func_rvec_size()
 @endif
 */
void func_rvec_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_RVEC){ FUNC_ERROR_ARG1("func_rvec_p_del",f); }
  if(f->p.rvec!=NULL){
    f->p.rvec->x=rvec_free(func_rvec_size(f),f->p.rvec->x);
    free(f->p.rvec);
    f->p.rvec=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: rvec p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rvec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_rvec_p_del(), rvec_allocate_clone_rvec(), func_rvec_size()
 @else
 @brief 数式処理の実ベクトル・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rvec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_rvec_p_del(), rvec_allocate_clone_rvec(), func_rvec_size()
 @endif
 */
void func_rvec_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_RVEC){ FUNC_ERROR_ARG2("func_rvec_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_rvec_p_del(f); }
  f->ptype=FUNC_P_RVEC;
  f->p.mem=malloc(sizeof(func_rvec_struct));
  f->p.rvec->n=g->p.rvec->n;
  f->p.rvec->x=rvec_allocate_clone_rvec(func_rvec_size(g),g->p.rvec->x);
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rvec p resize.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_rvec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_rvec_p_new(), rvec_free(), func_rvec_size(), rvec_allocate()
 @else
 @brief 数式処理の実ベクトル・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_rvec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_rvec_p_new(), rvec_free(), func_rvec_size(), rvec_allocate()
 @endif
 */
void func_rvec_p_resize(func_t *f, int n)
{
  if(func_ptype(f)!=FUNC_P_RVEC){ FUNC_ERROR_ARG1("func_rvec_p_resize",f); }
  if(f->p.rvec==NULL){ func_rvec_p_new(f); }
  if(n>0){
    f->p.rvec->x=rvec_free(func_rvec_size(f),f->p.rvec->x);
    f->p.rvec->n=n;
    f->p.rvec->x=rvec_allocate(n);
  }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rvec size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rvec->n`.
 @code{.c}
 int result = func_rvec_size(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実ベクトル・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rvec->n`。
 @code{.c}
 int result = func_rvec_size(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_rvec_size(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL){ FUNC_ERROR_ARG1("func_rvec_size",f); }
  return f->p.rvec->n;
}

/**
 @if en
 @brief Symbolic expressions: rvec at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rvec->x[i]`.
 @code{.c}
 rmulti * result = func_rvec_at(f, i);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の実ベクトル・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rvec->x[i]`。
 @code{.c}
 rmulti * result = func_rvec_at(f, i);
 @endcode
 @see func_ptype()
 @endif
 */
rmulti *func_rvec_at(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL || f->p.rvec->x==NULL || i<0 || i>=f->p.rvec->n){ FUNC_ERROR_ARG1("func_rvec_at",f); }  
  return f->p.rvec->x[i];
}

/**
 @if en
 @brief Access the rvec payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.rvec->x`.
 @code{.c}
 rmulti ** result = func_rvec_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 実ベクトルの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.rvec->x`。
 @code{.c}
 rmulti ** result = func_rvec_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
rmulti **func_rvec_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL){ FUNC_ERROR_ARG1("func_rvec_p",f); }
  return f->p.rvec->x;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rvec get.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_real_rmulti(func_rvec_at(f,i))`.
 @code{.c}
 func_t * result = func_rvec_get(f, i);
 @endcode
 @see func_rvec_at()
 @else
 @brief 数式処理の実ベクトル・取得。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_real_rmulti(func_rvec_at(f,i))`。
 @code{.c}
 func_t * result = func_rvec_get(f, i);
 @endcode
 @see func_rvec_at()
 @endif
 */
func_t *func_rvec_get(func_t *f, int i)
{
  return func_real_rmulti(func_rvec_at(f,i));
}

/**
 @if en
 @brief Symbolic expressions: rvec set.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_rvec_set(f, i, g);
 @endcode
 @see func_ptype(), func_evalf(), func_is_real(), rset_r(), func_rvec_at()
 @else
 @brief 数式処理の実ベクトル・設定。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_rvec_set(f, i, g);
 @endcode
 @see func_ptype(), func_evalf(), func_is_real(), rset_r(), func_rvec_at()
 @endif
 */
void func_rvec_set(func_t *f, int i, func_t *g)
{
  func_t *a=NULL;
  if(f==NULL || func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL || i<0 || i>=f->p.rvec->n){ FUNC_ERROR_ARG2("func_rvec_set",f,g); }
  a=func_evalf(FR(g));
  if     (func_is_real(a))                          { rset_r(func_rvec_at(f,i),func_real_p(a)); }
  else if(func_is(a,"rvec") && func_rvec_size(a)==1){ rset_r(func_rvec_at(f,i),func_rvec_at(a,0)); }
  else{ FUNC_ERROR_ARG2("func_rvec_set",f,g); } 
  a=func_del(a);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rvec.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_rvec(n);
 @endcode
 @see func_new(), func_rvec_p_resize()
 @else
 @brief 数式処理の実ベクトル。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_rvec(n);
 @endcode
 @see func_new(), func_rvec_p_resize()
 @endif
 */
func_t *func_rvec(int n)
{
  func_t *f=NULL;
  f=func_new("rvec");
  func_rvec_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Compare rvec operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `rvec_cmp(func_rvec_size(f),f->p.rvec->x,func_rvec_size(g),g->p.rvec->x)`.
 @code{.c}
 int result = func_rvec_cmp(f, g);
 @endcode
 @see func_is(), func_rvec_size()
 @else
 @brief 実ベクトルを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `rvec_cmp(func_rvec_size(f),f->p.rvec->x,func_rvec_size(g),g->p.rvec->x)`。
 @code{.c}
 int result = func_rvec_cmp(f, g);
 @endcode
 @see func_is(), func_rvec_size()
 @endif
 */
int func_rvec_cmp(func_t *f, func_t *g)
{
  if(!func_is(f,"rvec") || !func_is(g,"rvec")){ FUNC_ERROR_ARG2("func_rvec_cmp",f,g); }
  return rvec_cmp(func_rvec_size(f),f->p.rvec->x,func_rvec_size(g),g->p.rvec->x);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rvec get cvec.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_rvec_get_cvec(g);
 @endcode
 @see func_is(), func_cvec(), func_rvec_size(), cvec_set_rvec(), func_cvec_size()
 @else
 @brief 数式処理の実ベクトル・取得・複素ベクトル。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_rvec_get_cvec(g);
 @endcode
 @see func_is(), func_cvec(), func_rvec_size(), cvec_set_rvec(), func_cvec_size()
 @endif
 */
func_t *func_rvec_get_cvec(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL || !func_is(g,"rvec")){ FUNC_ERROR_ARG1("func_rvec_get_cvec",g); }
  f=func_cvec(func_rvec_size(g));
  cvec_set_rvec(func_cvec_size(f),func_cvec_p(f),func_rvec_p(g));
  return f;
}

//EOF
