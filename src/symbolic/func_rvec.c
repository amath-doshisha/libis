/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"

#define FR(F) libis_func_retain(F)

///////////////////////////////////////////////////

/**
 @if en
 @brief Print the real vector expression.
 @param[in] f Expression node f.
 @details Print up to five significant digits per component. No return value.
 @code{.c}
 libis_func_print_rvec(f);
 @endcode
 @see libis_func_rvec_size(), mpfr_printf(), libis_func_rvec_at()
 @else
 @brief 式に格納した実ベクトルを表示する。
 @param[in] f 式ノード f。
 @details 各成分を有効数字 5 桁まで表示する。戻り値なし。
 @code{.c}
 libis_func_print_rvec(f);
 @endcode
 @see libis_func_rvec_size(), mpfr_printf(), libis_func_rvec_at()
 @endif
 */
void libis_func_print_rvec(func_t *f)
{
  int i;
  //printf("real[");
  printf("[");
  for(i=0; i<libis_func_rvec_size(f); i++){
    mpfr_printf("%.5Rg",libis_func_rvec_at(f,i));
    if(i<(libis_func_rvec_size(f))-1) printf(" ");
  }
  printf("]");
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the real vector payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_rvec_p_new(f);
 @endcode
 @see libis_func_rvec_p_del()
 @else
 @brief f の実ベクトルデータを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_rvec_p_new(f);
 @endcode
 @see libis_func_rvec_p_del()
 @endif
 */
void libis_func_rvec_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ libis_func_rvec_p_del(f); }
  f->ptype=FUNC_P_RVEC;
  f->p.mem=malloc(sizeof(func_rvec_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.rvec->n=0;
  f->p.rvec->x=NULL;
}

/**
 @if en
 @brief Release the real vector payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rvec_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rvec_free(), libis_func_rvec_size()
 @else
 @brief f の実ベクトルデータを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rvec_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rvec_free(), libis_func_rvec_size()
 @endif
 */
void libis_func_rvec_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_RVEC){ FUNC_ERROR_ARG1("libis_func_rvec_p_del",f); }
  if(f->p.rvec!=NULL){
    f->p.rvec->x=libis_rvec_free(libis_func_rvec_size(f),f->p.rvec->x);
    free(f->p.rvec);
    f->p.rvec=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the real vector payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Source vector expression distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rvec_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_rvec_p_del(), libis_rvec_allocate_clone_rvec(), libis_func_rvec_size()
 @else
 @brief g の実ベクトルデータを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f とは異なる複製元のベクトルを保持するノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rvec_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_rvec_p_del(), libis_rvec_allocate_clone_rvec(), libis_func_rvec_size()
 @endif
 */
void libis_func_rvec_p_clone(func_t *f, func_t *g)
{
  if(libis_func_ptype(g)!=FUNC_P_RVEC){ FUNC_ERROR_ARG2("libis_func_rvec_p_clone",f,g); }
  if(f->p.mem!=NULL){ libis_func_rvec_p_del(f); }
  f->ptype=FUNC_P_RVEC;
  f->p.mem=malloc(sizeof(func_rvec_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.rvec->n=g->p.rvec->n;
  f->p.rvec->x=libis_rvec_allocate_clone_rvec(libis_func_rvec_size(g),g->p.rvec->x);
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Discard the entries and allocate a length-n vector when n is nonnegative.
 @param[in,out] f Expression to update.
 @param[in] n Nonnegative vector length.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rvec_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_rvec_p_new(), libis_rvec_free(), libis_func_rvec_size(), libis_rvec_allocate()
 @else
 @brief n が非負なら既存の要素を破棄し、長さ n のベクトルを確保する。
 @param[in,out] f 更新対象の式。
 @param[in] n ベクトルの長さ（0 以上）。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rvec_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_rvec_p_new(), libis_rvec_free(), libis_func_rvec_size(), libis_rvec_allocate()
 @endif
 */
void libis_func_rvec_p_resize(func_t *f, int n)
{
  if(libis_func_ptype(f)!=FUNC_P_RVEC){ FUNC_ERROR_ARG1("libis_func_rvec_p_resize",f); }
  if(f->p.rvec==NULL){ libis_func_rvec_p_new(f); }
  if(n>=0){
    f->p.rvec->x=libis_rvec_free(libis_func_rvec_size(f),f->p.rvec->x);
    f->p.rvec->n=n;
    f->p.rvec->x=libis_rvec_allocate(n);
  }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Return the length of the real vector.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rvec_size(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実ベクトルの要素数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rvec_size(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_rvec_size(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL){ FUNC_ERROR_ARG1("libis_func_rvec_size",f); }
  return f->p.rvec->n;
}

/**
 @if en
 @brief Borrow the element at index i.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 rmulti * result = libis_func_rvec_at(f, i);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 添字 i の要素を借用する。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 rmulti * result = libis_func_rvec_at(f, i);
 @endcode
 @see libis_func_ptype()
 @endif
 */
rmulti *libis_func_rvec_at(func_t *f, int i)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL || f->p.rvec->x==NULL || i<0 || i>=f->p.rvec->n){ FUNC_ERROR_ARG1("libis_func_rvec_at",f); }
  return f->p.rvec->x[i];
}

/**
 @if en
 @brief Access the rvec payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 rmulti ** result = libis_func_rvec_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実ベクトルの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 rmulti ** result = libis_func_rvec_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
rmulti **libis_func_rvec_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL){ FUNC_ERROR_ARG1("libis_func_rvec_p",f); }
  return f->p.rvec->x;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Copy element i into a scalar expression.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_rvec_get(f, i);
 @endcode
 @see libis_func_rvec_at()
 @else
 @brief 要素 i をスカラー式に複製する。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_rvec_get(f, i);
 @endcode
 @see libis_func_rvec_at()
 @endif
 */
func_t *libis_func_rvec_get(func_t *f, int i)
{
  return libis_func_real_rmulti(libis_func_rvec_at(f,i));
}

/**
 @if en
 @brief Evaluate g and store its value at index i.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression evaluating to a real scalar or a one-element real vector.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_rvec_set(f, i, g);
 @endcode
 @see libis_func_ptype(), libis_func_evalf(), libis_func_is_real(), libis_rset_r(), libis_func_rvec_at()
 @else
 @brief g を数値評価して添字 i の要素に格納する。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 評価結果が実スカラーまたは要素数 1 の実ベクトルになる式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_rvec_set(f, i, g);
 @endcode
 @see libis_func_ptype(), libis_func_evalf(), libis_func_is_real(), libis_rset_r(), libis_func_rvec_at()
 @endif
 */
void libis_func_rvec_set(func_t *f, int i, func_t *g)
{
  func_t *a=NULL;
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RVEC || f->p.rvec==NULL || i<0 || i>=f->p.rvec->n){ FUNC_ERROR_ARG2("libis_func_rvec_set",f,g); }
  a=libis_func_evalf(FR(g));
  if     (libis_func_is_real(a))                          { libis_rset_r(libis_func_rvec_at(f,i),libis_func_real_p(a)); }
  else if(libis_func_is(a,"rvec") && libis_func_rvec_size(a)==1){ libis_rset_r(libis_func_rvec_at(f,i),libis_func_rvec_at(a,0)); }
  else{ FUNC_ERROR_ARG2("libis_func_rvec_set",f,g); }
  a=libis_func_del(a);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Create an expression holding a real vector.
 @param[in] n Nonnegative vector length.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_rvec(n);
 @endcode
 @see libis_func_new(), libis_func_rvec_p_resize()
 @else
 @brief 実ベクトルを格納する式を作る。
 @param[in] n ベクトルの長さ（0 以上）。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_rvec(n);
 @endcode
 @see libis_func_new(), libis_func_rvec_p_resize()
 @endif
 */
func_t *libis_func_rvec(int n)
{
  func_t *f=NULL;
  f=libis_func_new("rvec");
  libis_func_rvec_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Compare rvec operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return First nonzero element comparison in index order. For ties return −1, 0 or 1 for a shorter, equal-length or longer first vector.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rvec_cmp(f, g);
 @endcode
 @see libis_func_is(), libis_func_rvec_size()
 @else
 @brief 実ベクトルを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 添字順に要素を比較して最初の非零の比較結果を返す。同じなら先頭のベクトルが短いとき −1、同じ長さなら 0、長いとき 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rvec_cmp(f, g);
 @endcode
 @see libis_func_is(), libis_func_rvec_size()
 @endif
 */
int libis_func_rvec_cmp(func_t *f, func_t *g)
{
  if(!libis_func_is(f,"rvec") || !libis_func_is(g,"rvec")){ FUNC_ERROR_ARG2("libis_func_rvec_cmp",f,g); }
  return libis_rvec_cmp(libis_func_rvec_size(f),f->p.rvec->x,libis_func_rvec_size(g),g->p.rvec->x);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Create a complex vector from a real vector with zero imaginary parts.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_rvec_get_cvec(g);
 @endcode
 @see libis_func_is(), libis_func_cvec(), libis_func_rvec_size(), libis_cvec_set_rvec(), libis_func_cvec_size()
 @else
 @brief 実ベクトルから虚部が零の複素ベクトルを作る。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_rvec_get_cvec(g);
 @endcode
 @see libis_func_is(), libis_func_cvec(), libis_func_rvec_size(), libis_cvec_set_rvec(), libis_func_cvec_size()
 @endif
 */
func_t *libis_func_rvec_get_cvec(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL || !libis_func_is(g,"rvec")){ FUNC_ERROR_ARG1("libis_func_rvec_get_cvec",g); }
  f=libis_func_cvec(libis_func_rvec_size(g));
  libis_cvec_set_rvec(libis_func_cvec_size(f),libis_func_cvec_p(f),libis_func_rvec_p(g));
  return f;
}

//EOF
