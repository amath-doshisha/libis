/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_cmat.h"

#define FR(F) libis_func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Print the real matrix expression.
 @param[in] f Expression node f.
 @details Print up to five significant digits per component and separate rows with semicolons. No return value.
 @code{.c}
 libis_func_print_rmat(f);
 @endcode
 @see libis_func_rmat_rows(), libis_func_rmat_cols(), mpfr_printf(), libis_func_rmat_at()
 @else
 @brief 式に格納した実行列を表示する。
 @param[in] f 式ノード f。
 @details 各成分を有効数字 5 桁まで表示し、行をセミコロンで区切る。戻り値なし。
 @code{.c}
 libis_func_print_rmat(f);
 @endcode
 @see libis_func_rmat_rows(), libis_func_rmat_cols(), mpfr_printf(), libis_func_rmat_at()
 @endif
 */
void libis_func_print_rmat(func_t *f)
{
  int i,j;
  //printf("real[");
  printf("[");
  for(i=0; i<libis_func_rmat_rows(f); i++){
    for(j=0; j<libis_func_rmat_cols(f); j++){
      mpfr_printf("%.5Rg",libis_func_rmat_at(f,i,j));
      if(j<(libis_func_rmat_cols(f))-1) printf(" ");
    }
    if(i<(libis_func_rmat_rows(f))-1) printf("; ");
  }
  printf("]");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the real matrix payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_rmat_p_new(f);
 @endcode
 @see libis_func_rmat_p_del()
 @else
 @brief f の実行列データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_rmat_p_new(f);
 @endcode
 @see libis_func_rmat_p_del()
 @endif
 */
void libis_func_rmat_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ libis_func_rmat_p_del(f); }
  f->ptype=FUNC_P_RMAT;
  f->p.mem=malloc(sizeof(func_rmat_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.rmat->LD=0;
  f->p.rmat->m=0;
  f->p.rmat->n=0;
  f->p.rmat->A=NULL;
}

/**
 @if en
 @brief Release the real matrix payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rmat_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rmat_free()
 @else
 @brief f の実行列データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rmat_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_rmat_free()
 @endif
 */
void libis_func_rmat_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_RMAT){ FUNC_ERROR_ARG1("libis_func_rmat_p_del",f); }
  if(f->p.rmat!=NULL){
    f->p.rmat->A=libis_rmat_free(f->p.rmat->LD,f->p.rmat->n,f->p.rmat->A);
    free(f->p.rmat);
    f->p.rmat=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the real matrix payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Source matrix expression distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rmat_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_p_del(), libis_rmat_allocate_clone()
 @else
 @brief g の実行列データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f とは異なる複製元の行列を保持するノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rmat_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_p_del(), libis_rmat_allocate_clone()
 @endif
 */
void libis_func_rmat_p_clone(func_t *f, func_t *g)
{
  if(libis_func_ptype(g)!=FUNC_P_RMAT){ FUNC_ERROR_ARG2("libis_func_rmat_p_clone",f,g); }
  if(f->p.mem!=NULL){ libis_func_rmat_p_del(f); }
  f->ptype=FUNC_P_RMAT;
  f->p.mem=malloc(sizeof(func_rmat_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.rmat->LD=g->p.rmat->LD;
  f->p.rmat->m=g->p.rmat->m;
  f->p.rmat->n=g->p.rmat->n;
  f->p.rmat->A=libis_rmat_allocate_clone(g->p.rmat->LD,g->p.rmat->n,g->p.rmat->A);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Discard the entries and allocate an m-by-n matrix when both dimensions are nonnegative.
 @param[in,out] f Expression to update.
 @param[in] m Nonnegative row count.
 @param[in] n Nonnegative column count.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_rmat_p_resize(f, m, n);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_p_new(), libis_rmat_free(), libis_rmat_allocate()
 @else
 @brief 両方の寸法が非負なら既存の要素を破棄して m 行 n 列の行列を確保する。
 @param[in,out] f 更新対象の式。
 @param[in] m 行数（0 以上）。
 @param[in] n 列数（0 以上）。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_rmat_p_resize(f, m, n);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_p_new(), libis_rmat_free(), libis_rmat_allocate()
 @endif
 */
void libis_func_rmat_p_resize(func_t *f, int m, int n)
{
  if(libis_func_ptype(f)!=FUNC_P_RMAT){ FUNC_ERROR_ARG1("libis_func_rmat_p_resize",f); }
  if(f->p.rmat==NULL){ libis_func_rmat_p_new(f); }
  if(m>=0 && n>=0){
    f->p.rmat->A=libis_rmat_free(f->p.rmat->LD,f->p.rmat->n,f->p.rmat->A);
    f->p.rmat->LD=m;
    f->p.rmat->m=m;
    f->p.rmat->n=n;
    f->p.rmat->A=libis_rmat_allocate(m,n);
  }
}

////////////////////////////////////////////////

/**
 @if en
 @brief Create an expression holding a real matrix.
 @param[in] m Nonnegative row count.
 @param[in] n Nonnegative column count.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_rmat(m, n);
 @endcode
 @see libis_func_new(), libis_func_rmat_p_resize()
 @else
 @brief 実行列を格納する式を作る。
 @param[in] m 行数（0 以上）。
 @param[in] n 列数（0 以上）。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_rmat(m, n);
 @endcode
 @see libis_func_new(), libis_func_rmat_p_resize()
 @endif
 */
func_t *libis_func_rmat(int m, int n)
{
  func_t *f=NULL;
  f=libis_func_new("rmat");
  libis_func_rmat_p_resize(f,m,n);
  return f;
}

/**
 @if en
 @brief Compare rmat operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return First nonzero scalar comparison in the common submatrix, in column-major order. Break ties by row count and then column count, returning zero if both agree.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rmat_cmp(f, g);
 @endcode
 @see libis_func_is()
 @else
 @brief 実行列を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 共通部分を列優先で比較して最初の非零の比較結果を返す。同じなら行数、列数の順に比較し、両方同じなら 0。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rmat_cmp(f, g);
 @endcode
 @see libis_func_is()
 @endif
 */
int libis_func_rmat_cmp(func_t *f, func_t *g)
{
  if(!libis_func_is(f,"rmat") || !libis_func_is(g,"rmat")){ FUNC_ERROR_ARG2("libis_func_rmat_cmp",f,g); }
  return libis_rmat_cmp(f->p.rmat->m,f->p.rmat->n,f->p.rmat->A,f->p.rmat->LD,
		  g->p.rmat->m,g->p.rmat->n,g->p.rmat->A,g->p.rmat->LD);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Return the row count of the real matrix.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rmat_rows(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実行列の行数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rmat_rows(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_rmat_rows(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("libis_func_rmat_rows",f); }
  return f->p.rmat->m;
}

/**
 @if en
 @brief Return the column count of the real matrix.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rmat_cols(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実行列の列数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rmat_cols(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_rmat_cols(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("libis_func_rmat_cols",f); }
  return f->p.rmat->n;
}

/**
 @if en
 @brief Return the column stride in elements of the real matrix.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rmat_ld(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実行列の列間隔（要素数）を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rmat_ld(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_rmat_ld(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("libis_func_rmat_ld",f); }
  return f->p.rmat->LD;
}

/**
 @if en
 @brief Borrow the element at row i and column j.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @return Borrowed rmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 rmulti * result = libis_func_rmat_at(f, i, j);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 行 i、列 j の要素を借用する。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @return 借用する rmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 rmulti * result = libis_func_rmat_at(f, i, j);
 @endcode
 @see libis_func_ptype()
 @endif
 */
rmulti *libis_func_rmat_at(func_t *f, int i, int j)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL || f->p.rmat->A==NULL || i<0 || j<0 || i>=f->p.rmat->m || j>=f->p.rmat->n){ FUNC_ERROR_ARG1("libis_func_rmat_at",f); }
  return MAT(f->p.rmat->A,i,j,f->p.rmat->LD);
}

/**
 @if en
 @brief Access the rmat payload.
 @param[in] f Expression node f.
 @return Borrowed rmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 rmulti ** result = libis_func_rmat_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 実行列の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する rmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 rmulti ** result = libis_func_rmat_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
rmulti **libis_func_rmat_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL){ FUNC_ERROR_ARG1("libis_func_rmat_p",f); }
  return f->p.rmat->A;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Set row i from the evaluated entries of g.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression evaluating to a real vector of the column count, or a real scalar for a single column.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_rmat_set_row(f, i, g);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_rows(), libis_func_evalf(), libis_func_is_real(), libis_func_rmat_cols()
 @else
 @brief g の各要素の評価値を行 i に格納する。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 評価結果が列数と同じ長さの実ベクトルになる式。1 列の場合は実スカラーでもよい。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_rmat_set_row(f, i, g);
 @endcode
 @see libis_func_ptype(), libis_func_rmat_rows(), libis_func_evalf(), libis_func_is_real(), libis_func_rmat_cols()
 @endif
 */
void libis_func_rmat_set_row(func_t *f, int i, func_t *g)
{
  int j;
  func_t *a=NULL;
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_RMAT || f->p.rmat==NULL || i<0 || i>=libis_func_rmat_rows(f)){ FUNC_ERROR_ARG2("libis_func_rmat_set_row",f,g); }
  a=libis_func_evalf(FR(g));
  if(libis_func_is_real(a)){
    if(libis_func_rmat_cols(f)==1){ libis_rset_r(libis_func_rmat_at(f,i,0),libis_func_real_p(a)); }
    else{ FUNC_ERROR_ARG2("libis_func_rmat_set_row",f,g); }
  }else if(libis_func_is(a,"rvec")){
    if(libis_func_rmat_cols(f)==libis_func_rvec_size(a)){
      for(j=0; j<libis_func_rmat_cols(f); j++){ libis_rset_r(MAT(libis_func_rmat_p(f),i,j,libis_func_rmat_ld(f)),libis_func_rvec_at(a,j)); }
    }else{ FUNC_ERROR_ARG2("libis_func_rmat_set_row",f,g); }
  }else{ FUNC_ERROR_ARG2("libis_func_rmat_set_row",f,g); }
  a=libis_func_del(a);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Create a complex matrix from a real matrix with zero imaginary parts.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_rmat_get_cmat(g);
 @endcode
 @see libis_func_is(), libis_func_cmat(), libis_func_rmat_rows(), libis_func_rmat_cols(), libis_cmat_copy_rmat()
 @else
 @brief 実行列から虚部が零の複素行列を作る。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_rmat_get_cmat(g);
 @endcode
 @see libis_func_is(), libis_func_cmat(), libis_func_rmat_rows(), libis_func_rmat_cols(), libis_cmat_copy_rmat()
 @endif
 */
func_t *libis_func_rmat_get_cmat(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL || !libis_func_is(g,"rmat")){ FUNC_ERROR_ARG1("libis_func_rmat_get_cmat",g); }
  f=libis_func_cmat(libis_func_rmat_rows(g),libis_func_rmat_cols(g));
  libis_cmat_copy_rmat(libis_func_cmat_rows(f),libis_func_cmat_cols(f),libis_func_cmat_p(f),libis_func_cmat_ld(f),libis_func_rmat_p(g),libis_func_rmat_ld(g));
  return f;
}

//EOF
