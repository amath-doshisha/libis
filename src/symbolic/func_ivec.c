/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_func.h"

#define FR(F) libis_func_retain(F)

///////////////////////////////////////////////////

/**
 @if en
 @brief Print the integer vector expression.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_print_ivec(f);
 @endcode
 @see libis_func_ivec_size(), libis_func_ivec_at()
 @else
 @brief 式に格納した整数ベクトルを表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_print_ivec(f);
 @endcode
 @see libis_func_ivec_size(), libis_func_ivec_at()
 @endif
 */
void libis_func_print_ivec(func_t *f)
{
  int i;
  printf("int[");
  for(i=0; i<libis_func_ivec_size(f); i++){
    printf("%d",libis_func_ivec_at(f,i));
    if(i<(libis_func_ivec_size(f))-1) printf(" ");
  }
  printf("]");
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the integer vector payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_ivec_p_new(f);
 @endcode
 @see libis_func_ivec_p_del()
 @else
 @brief f の整数ベクトルデータを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_ivec_p_new(f);
 @endcode
 @see libis_func_ivec_p_del()
 @endif
 */
void libis_func_ivec_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ libis_func_ivec_p_del(f); }
  f->ptype=FUNC_P_IVEC;
  f->p.mem=malloc(sizeof(func_ivec_struct));
  if(!f->p.mem) LIBIS_FAIL();
  f->p.ivec->n=0;
  f->p.ivec->x=NULL;
}

/**
 @if en
 @brief Release the integer vector payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_ivec_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_ivec_free()
 @else
 @brief f の整数ベクトルデータを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_ivec_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_ivec_free()
 @endif
 */
void libis_func_ivec_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_IVEC){ FUNC_ERROR_ARG1("libis_func_ivec_p_del",f); }
  if(f->p.ivec!=NULL){
    f->p.ivec->x=libis_ivec_free(f->p.ivec->x);
    free(f->p.ivec);
    f->p.ivec=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the integer vector payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Source vector expression distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_ivec_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_ivec_p_del(), libis_ivec_allocate(), libis_ivec_copy()
 @else
 @brief g の整数ベクトルデータを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f とは異なる複製元のベクトルを保持するノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_ivec_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_ivec_p_del(), libis_ivec_allocate(), libis_ivec_copy()
 @endif
 */
void libis_func_ivec_p_clone(func_t *f, func_t *g)
{
  int n;
  if(libis_func_ptype(g)!=FUNC_P_IVEC){ FUNC_ERROR_ARG2("libis_func_ivec_p_clone",f,g); }
  if(f->p.mem!=NULL){ libis_func_ivec_p_del(f); }
  f->ptype=FUNC_P_IVEC;
  f->p.mem=malloc(sizeof(func_ivec_struct));
  if(!f->p.mem) LIBIS_FAIL();
  n=g->p.ivec->n;
  f->p.ivec->n=n;
  f->p.ivec->x=libis_ivec_allocate(n);
  libis_ivec_copy(n,f->p.ivec->x,g->p.ivec->x);
}

/////////////////////////////////////////

/**
 @if en
 @brief Discard the entries and allocate a length-n vector when n is nonnegative.
 @param[in,out] f Expression to update.
 @param[in] n Nonnegative vector length.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_ivec_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_ivec_p_new(), libis_ivec_free(), libis_ivec_allocate()
 @else
 @brief n が非負なら既存の要素を破棄し、長さ n のベクトルを確保する。
 @param[in,out] f 更新対象の式。
 @param[in] n ベクトルの長さ（0 以上）。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_ivec_p_resize(f, n);
 @endcode
 @see libis_func_ptype(), libis_func_ivec_p_new(), libis_ivec_free(), libis_ivec_allocate()
 @endif
 */
void libis_func_ivec_p_resize(func_t *f, int n)
{
  if(libis_func_ptype(f)!=FUNC_P_IVEC){ FUNC_ERROR_ARG1("libis_func_ivec_p_resize",f); }
  if(f->p.ivec==NULL){ libis_func_ivec_p_new(f); }
  if(n>=0){
    f->p.ivec->x=libis_ivec_free(f->p.ivec->x);
    f->p.ivec->n=n;
    f->p.ivec->x=libis_ivec_allocate(n);
  }
}

/////////////////////////////////////////

/**
 @if en
 @brief Return the length of the integer vector.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_ivec_size(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 整数ベクトルの要素数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_ivec_size(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_ivec_size(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL){ FUNC_ERROR_ARG1("libis_func_ivec_size",f); }
  return f->p.ivec->n;
}

/**
 @if en
 @brief Return the integer at index i.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_ivec_at(f, i);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 添字 i の整数を返す。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_ivec_at(f, i);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_ivec_at(func_t *f, int i)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL || f->p.ivec->x==NULL || i<0 || i>=f->p.ivec->n){ FUNC_ERROR_ARG1("libis_func_ivec_at",f); }
  return f->p.ivec->x[i];
}

/**
 @if en
 @brief Access the ivec payload.
 @param[in] f Expression node f.
 @return Borrowed int *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int * result = libis_func_ivec_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 整数ベクトルの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する int *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int * result = libis_func_ivec_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int *libis_func_ivec_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL){ FUNC_ERROR_ARG1("libis_func_ivec_p",f); }
  return f->p.ivec->x;
}

/////////////////////////////////////////

/**
 @if en
 @brief Create an expression holding an integer vector.
 @param[in] n Nonnegative vector length.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_ivec(n);
 @endcode
 @see libis_func_new(), libis_func_ivec_p_resize()
 @else
 @brief 整数ベクトルを格納する式を作る。
 @param[in] n ベクトルの長さ（0 以上）。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_ivec(n);
 @endcode
 @see libis_func_new(), libis_func_ivec_p_resize()
 @endif
 */
func_t *libis_func_ivec(int n)
{
  func_t *f=NULL;
  f=libis_func_new("ivec");
  libis_func_ivec_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Compare ivec operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return First nonzero element comparison in index order. For ties return −1, 0 or 1 for a shorter, equal-length or longer first vector.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_ivec_cmp(f, g);
 @endcode
 @see libis_func_is(), libis_func_ivec_size()
 @else
 @brief 整数ベクトルを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 添字順に要素を比較して最初の非零の比較結果を返す。同じなら先頭のベクトルが短いとき −1、同じ長さなら 0、長いとき 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_ivec_cmp(f, g);
 @endcode
 @see libis_func_is(), libis_func_ivec_size()
 @endif
 */
int libis_func_ivec_cmp(func_t *f, func_t *g)
{
  if(!libis_func_is(f,"ivec") || !libis_func_is(g,"ivec")){ FUNC_ERROR_ARG2("libis_func_ivec_cmp",f,g); }
  return libis_ivec_cmp(libis_func_ivec_size(f),f->p.ivec->x,libis_func_ivec_size(g),g->p.ivec->x);
}

//EOF
