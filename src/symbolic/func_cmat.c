/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_cmulti.h"
#include"is_cmat.h"

#define FR(F) func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print cmat.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_print_cmat(f);
 @endcode
 @see func_cmat_rows(), func_cmat_cols(), cis_real(), func_cmat_at(), mpfr_printf()
 @else
 @brief 数式処理の表示・複素行列。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_print_cmat(f);
 @endcode
 @see func_cmat_rows(), func_cmat_cols(), cis_real(), func_cmat_at(), mpfr_printf()
 @endif
 */
void func_print_cmat(func_t *f)
{
  int i,j;
  //printf("complex[");
  printf("[");
  for(i=0; i<func_cmat_rows(f); i++){
    for(j=0; j<func_cmat_cols(f); j++){
      if(cis_real(func_cmat_at(f,i,j))){
	mpfr_printf("%.5Rg",C_R(func_cmat_at(f,i,j)));
      }else if(cis_pure_imaginary(func_cmat_at(f,i,j))){
	mpfr_printf("%.5Rg*I",C_I(func_cmat_at(f,i,j)));
      }else{
	mpfr_printf("%.5Rg%+.5Rg*I",C_R(func_cmat_at(f,i,j)),C_I(func_cmat_at(f,i,j)));
      }
      if(j<(func_cmat_cols(f))-1) printf(" ");
    }
    if(i<(func_cmat_rows(f))-1) printf("; ");
  }
  printf("]");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Construct cmat p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_cmat_p_new(f);
 @endcode
 @see func_cmat_p_del()
 @else
 @brief 複素行列・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_cmat_p_new(f);
 @endcode
 @see func_cmat_p_del()
 @endif
 */
void func_cmat_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_cmat_p_del(f); }
  f->ptype=FUNC_P_CMAT;
  f->p.mem=malloc(sizeof(func_cmat_struct));
  f->p.cmat->LD=0;
  f->p.cmat->m=0;
  f->p.cmat->n=0;
  f->p.cmat->A=NULL;
}

/**
 @if en
 @brief Symbolic expressions: cmat p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmat_p_del(f);
 @endcode
 @see func_ptype(), cmat_free(), func_cmat_ld(), func_cmat_cols(), func_cmat_p()
 @else
 @brief 数式処理の複素行列・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmat_p_del(f);
 @endcode
 @see func_ptype(), cmat_free(), func_cmat_ld(), func_cmat_cols(), func_cmat_p()
 @endif
 */
void func_cmat_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_CMAT){ FUNC_ERROR_ARG1("func_cmat_p_del",f); }
  if(f->p.cmat!=NULL){
    f->p.cmat->A=cmat_free(func_cmat_ld(f),func_cmat_cols(f),func_cmat_p(f));
    free(f->p.cmat);
    f->p.cmat=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: cmat p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmat_p_clone(f, g);
 @endcode
 @see func_ptype(), func_cmat_p_del(), func_cmat_ld(), func_cmat_rows(), func_cmat_cols()
 @else
 @brief 数式処理の複素行列・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmat_p_clone(f, g);
 @endcode
 @see func_ptype(), func_cmat_p_del(), func_cmat_ld(), func_cmat_rows(), func_cmat_cols()
 @endif
 */
void func_cmat_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_CMAT){ FUNC_ERROR_ARG2("func_cmat_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_cmat_p_del(f); }
  f->ptype=FUNC_P_CMAT;
  f->p.mem=malloc(sizeof(func_cmat_struct));
  f->p.cmat->LD=func_cmat_ld(g);
  f->p.cmat->m=func_cmat_rows(g);
  f->p.cmat->n=func_cmat_cols(g);
  f->p.cmat->A=cmat_allocate_clone(func_cmat_ld(g),func_cmat_cols(g),func_cmat_p(g));
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cmat p resize.
 @param[in,out] f Expression to update.
 @param[in] m First dimension.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmat_p_resize(f, m, n);
 @endcode
 @see func_ptype(), func_cmat_p_new(), cmat_free(), func_cmat_ld(), func_cmat_cols()
 @else
 @brief 数式処理の複素行列・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] m 第1次元。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmat_p_resize(f, m, n);
 @endcode
 @see func_ptype(), func_cmat_p_new(), cmat_free(), func_cmat_ld(), func_cmat_cols()
 @endif
 */
void func_cmat_p_resize(func_t *f, int m, int n)
{
  if(func_ptype(f)!=FUNC_P_CMAT){ FUNC_ERROR_ARG1("func_cmat_p_resize",f); }
  if(f->p.cmat==NULL){ func_cmat_p_new(f); }
  if(m>0 && n>0){
    f->p.cmat->A=cmat_free(func_cmat_ld(f),func_cmat_cols(f),func_cmat_p(f));
    f->p.cmat->LD=m;
    f->p.cmat->m=m;
    f->p.cmat->n=n;
    f->p.cmat->A=cmat_allocate(m,n);
  }
}

////////////////////////////////////////////////


/**
 @if en
 @brief Symbolic expressions: cmat.
 @param[in] m First dimension.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_cmat(m, n);
 @endcode
 @see func_new(), func_cmat_p_resize()
 @else
 @brief 数式処理の複素行列。
 @param[in] m 第1次元。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_cmat(m, n);
 @endcode
 @see func_new(), func_cmat_p_resize()
 @endif
 */
func_t *func_cmat(int m, int n)
{
  func_t *f=NULL;
  f=func_new("cmat");
  func_cmat_p_resize(f,m,n);
  return f;
}

/**
 @if en
 @brief Compare cmat operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_cmat_cmp(f, g);
 @endcode
 @see func_is(), func_cmat_rows(), func_cmat_cols(), func_cmat_p(), func_cmat_ld()
 @else
 @brief 複素行列を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_cmat_cmp(f, g);
 @endcode
 @see func_is(), func_cmat_rows(), func_cmat_cols(), func_cmat_p(), func_cmat_ld()
 @endif
 */
int func_cmat_cmp(func_t *f, func_t *g)
{
  if(!func_is(f,"cmat") || !func_is(g,"cmat")){ FUNC_ERROR_ARG2("func_cmat_cmp",f,g); }
  return cmat_cmp(func_cmat_rows(f),func_cmat_cols(f),func_cmat_p(f),func_cmat_ld(f),
		  func_cmat_rows(g),func_cmat_cols(g),func_cmat_p(g),func_cmat_ld(g));
}

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cmat rows.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cmat->m`.
 @code{.c}
 int result = func_cmat_rows(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素行列・行数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cmat->m`。
 @code{.c}
 int result = func_cmat_rows(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_cmat_rows(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL){ FUNC_ERROR_ARG1("func_cmat_rows",f); }
  return f->p.cmat->m;
}

/**
 @if en
 @brief Symbolic expressions: cmat cols.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cmat->n`.
 @code{.c}
 int result = func_cmat_cols(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素行列・列数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cmat->n`。
 @code{.c}
 int result = func_cmat_cols(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_cmat_cols(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL){ FUNC_ERROR_ARG1("func_cmat_cols",f); }
  return f->p.cmat->n;
}

/**
 @if en
 @brief Symbolic expressions: cmat ld.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cmat->LD`.
 @code{.c}
 int result = func_cmat_ld(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素行列・列間隔。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cmat->LD`。
 @code{.c}
 int result = func_cmat_ld(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_cmat_ld(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL){ FUNC_ERROR_ARG1("func_cmat_ld",f); }
  return f->p.cmat->LD;
}

/**
 @if en
 @brief Symbolic expressions: cmat at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @return Borrowed cmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `MAT(f->p.cmat->A,i,j,f->p.cmat->LD)`.
 @code{.c}
 cmulti * result = func_cmat_at(f, i, j);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素行列・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @return 借用する cmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `MAT(f->p.cmat->A,i,j,f->p.cmat->LD)`。
 @code{.c}
 cmulti * result = func_cmat_at(f, i, j);
 @endcode
 @see func_ptype()
 @endif
 */
cmulti *func_cmat_at(func_t *f, int i, int j)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL || f->p.cmat->A==NULL || i<0 || j<0 || i>=f->p.cmat->m || j>=f->p.cmat->n){ FUNC_ERROR_ARG1("func_cmat_at",f); }  
  return MAT(f->p.cmat->A,i,j,f->p.cmat->LD);
}

/**
 @if en
 @brief Access the cmat payload.
 @param[in] f Expression node f.
 @return Borrowed cmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cmat->A`.
 @code{.c}
 cmulti ** result = func_cmat_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 複素行列の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する cmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cmat->A`。
 @code{.c}
 cmulti ** result = func_cmat_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
cmulti **func_cmat_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL){ FUNC_ERROR_ARG1("func_cmat_p",f); }
  return f->p.cmat->A;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cmat set row.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_cmat_set_row(f, i, g);
 @endcode
 @see func_ptype(), func_cmat_rows(), func_evalf(), func_is_real(), func_cmat_cols()
 @else
 @brief 数式処理の複素行列・設定・行。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_cmat_set_row(f, i, g);
 @endcode
 @see func_ptype(), func_cmat_rows(), func_evalf(), func_is_real(), func_cmat_cols()
 @endif
 */
void func_cmat_set_row(func_t *f, int i, func_t *g)
{
  int j;
  func_t *a=NULL;
  if(f==NULL || func_ptype(f)!=FUNC_P_CMAT || f->p.cmat==NULL || i<0 || i>=func_cmat_rows(f)){ FUNC_ERROR_ARG2("func_cmat_set_row",f,g); }
  a=func_evalf(FR(g));
  if     (func_is_real(a)    && func_cmat_cols(f)==1){ cset_r(func_cmat_at(f,i,0),func_real_p(a)); }
  else if(func_is_complex(a) && func_cmat_cols(f)==1){ cset_c  (func_cmat_at(f,i,0),func_complex_p(a)); }
  else if(func_is_rvec(a)){
    if(func_cmat_cols(f)==func_rvec_size(a)){
      for(j=0; j<func_cmat_cols(f); j++){ cset_r(MAT(func_cmat_p(f),i,j,func_cmat_ld(f)),func_rvec_at(a,j)); }
    }else{ FUNC_ERROR_ARG2("func_cmat_set_row",f,g); }
  }else if(func_is_cvec(a)){
    if(func_cmat_cols(f)==func_cvec_size(a)){
      for(j=0; j<func_cmat_cols(f); j++){ cset_c(MAT(func_cmat_p(f),i,j,func_cmat_ld(f)),func_cvec_at(a,j)); }
    }else{ FUNC_ERROR_ARG2("func_cmat_set_row",f,g); }
  }else{ FUNC_ERROR_ARG2("func_cmat_set_row",f,g); }
  a=func_del(a);
}

//EOF
