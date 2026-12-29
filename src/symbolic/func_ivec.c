/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_func.h"

#define FR(F) func_retain(F)

///////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print ivec.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_print_ivec(f);
 @endcode
 @see func_ivec_size(), func_ivec_at()
 @else
 @brief 数式処理の表示・整数ベクトル。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_print_ivec(f);
 @endcode
 @see func_ivec_size(), func_ivec_at()
 @endif
 */
void func_print_ivec(func_t *f)
{
  int i;
  printf("int[");
  for(i=0; i<func_ivec_size(f); i++){
    printf("%d",func_ivec_at(f,i));
    if(i<(func_ivec_size(f))-1) printf(" ");
  }
  printf("]");
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Construct ivec p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_ivec_p_new(f);
 @endcode
 @see func_ivec_p_del()
 @else
 @brief 整数ベクトル・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_ivec_p_new(f);
 @endcode
 @see func_ivec_p_del()
 @endif
 */
void func_ivec_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_ivec_p_del(f); }
  f->ptype=FUNC_P_IVEC;
  f->p.mem=malloc(sizeof(func_ivec_struct));
  f->p.ivec->n=0;
  f->p.ivec->x=NULL;
}

/**
 @if en
 @brief Symbolic expressions: ivec p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_ivec_p_del(f);
 @endcode
 @see func_ptype(), ivec_free()
 @else
 @brief 数式処理の整数ベクトル・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_ivec_p_del(f);
 @endcode
 @see func_ptype(), ivec_free()
 @endif
 */
void func_ivec_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_IVEC){ FUNC_ERROR_ARG1("func_ivec_p_del",f); }
  if(f->p.ivec!=NULL){
    f->p.ivec->x=ivec_free(f->p.ivec->x);
    free(f->p.ivec);
    f->p.ivec=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: ivec p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_ivec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_ivec_p_del(), ivec_allocate(), ivec_copy()
 @else
 @brief 数式処理の整数ベクトル・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_ivec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_ivec_p_del(), ivec_allocate(), ivec_copy()
 @endif
 */
void func_ivec_p_clone(func_t *f, func_t *g)
{
  int n;
  if(func_ptype(g)!=FUNC_P_IVEC){ FUNC_ERROR_ARG2("func_ivec_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_ivec_p_del(f); }
  f->ptype=FUNC_P_IVEC;
  f->p.mem=malloc(sizeof(func_ivec_struct));
  n=g->p.ivec->n;
  f->p.ivec->n=n;
  f->p.ivec->x=ivec_allocate(n);
  ivec_copy(n,f->p.ivec->x,g->p.ivec->x);
}

/////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: ivec p resize.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_ivec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_ivec_p_new(), ivec_free(), ivec_allocate()
 @else
 @brief 数式処理の整数ベクトル・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_ivec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_ivec_p_new(), ivec_free(), ivec_allocate()
 @endif
 */
void func_ivec_p_resize(func_t *f, int n)
{
  if(func_ptype(f)!=FUNC_P_IVEC){ FUNC_ERROR_ARG1("func_ivec_p_resize",f); }
  if(f->p.ivec==NULL){ func_ivec_p_new(f); }
  if(n>0){
    f->p.ivec->x=ivec_free(f->p.ivec->x);
    f->p.ivec->n=n;
    f->p.ivec->x=ivec_allocate(n);
  }
}

/////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: ivec size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.ivec->n`.
 @code{.c}
 int result = func_ivec_size(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の整数ベクトル・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.ivec->n`。
 @code{.c}
 int result = func_ivec_size(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_ivec_size(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL){ FUNC_ERROR_ARG1("func_ivec_size",f); }
  return f->p.ivec->n;
}

/**
 @if en
 @brief Symbolic expressions: ivec at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.ivec->x[i]`.
 @code{.c}
 int result = func_ivec_at(f, i);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の整数ベクトル・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.ivec->x[i]`。
 @code{.c}
 int result = func_ivec_at(f, i);
 @endcode
 @see func_ptype()
 @endif
 */
int func_ivec_at(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL || f->p.ivec->x==NULL || i<0 || i>=f->p.ivec->n){ FUNC_ERROR_ARG1("func_ivec_at",f); }
  return f->p.ivec->x[i];
}

/**
 @if en
 @brief Access the ivec payload.
 @param[in] f Expression node f.
 @return Borrowed int *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.ivec->x`.
 @code{.c}
 int * result = func_ivec_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 整数ベクトルの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する int *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.ivec->x`。
 @code{.c}
 int * result = func_ivec_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
int *func_ivec_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_IVEC || f->p.ivec==NULL){ FUNC_ERROR_ARG1("func_ivec_p",f); }
  return f->p.ivec->x;
}

/////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: ivec.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_ivec(n);
 @endcode
 @see func_new(), func_ivec_p_resize()
 @else
 @brief 数式処理の整数ベクトル。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_ivec(n);
 @endcode
 @see func_new(), func_ivec_p_resize()
 @endif
 */
func_t *func_ivec(int n)
{
  func_t *f=NULL;
  f=func_new("ivec");
  func_ivec_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Compare ivec operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `ivec_cmp(func_ivec_size(f),f->p.ivec->x,func_ivec_size(g),g->p.ivec->x)`.
 @code{.c}
 int result = func_ivec_cmp(f, g);
 @endcode
 @see func_is(), func_ivec_size()
 @else
 @brief 整数ベクトルを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `ivec_cmp(func_ivec_size(f),f->p.ivec->x,func_ivec_size(g),g->p.ivec->x)`。
 @code{.c}
 int result = func_ivec_cmp(f, g);
 @endcode
 @see func_is(), func_ivec_size()
 @endif
 */
int func_ivec_cmp(func_t *f, func_t *g)
{
  if(!func_is(f,"ivec") || !func_is(g,"ivec")){ FUNC_ERROR_ARG2("func_ivec_cmp",f,g); }
  return ivec_cmp(func_ivec_size(f),f->p.ivec->x,func_ivec_size(g),g->p.ivec->x);
}

//EOF
