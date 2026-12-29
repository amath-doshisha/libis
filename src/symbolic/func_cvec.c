/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_cmulti.h"
#include"is_cvec.h"

#define FR(F) func_retain(F)

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print cvec.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_print_cvec(f);
 @endcode
 @see func_cvec_size(), cis_real(), func_cvec_at(), mpfr_printf(), cis_pure_imaginary()
 @else
 @brief 数式処理の表示・複素ベクトル。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_print_cvec(f);
 @endcode
 @see func_cvec_size(), cis_real(), func_cvec_at(), mpfr_printf(), cis_pure_imaginary()
 @endif
 */
void func_print_cvec(func_t *f)
{
  int i;
  //printf("complex[");
  printf("[");
  for(i=0; i<func_cvec_size(f); i++){
    if(cis_real(func_cvec_at(f,i))){
      mpfr_printf("%.5Rg",C_R(func_cvec_at(f,i)));
    }else if(cis_pure_imaginary(func_cvec_at(f,i))){
      mpfr_printf("%.5Rg*I",C_I(func_cvec_at(f,i)));
    }else{
      mpfr_printf("%.5Rg%+.5Rg*I",C_R(func_cvec_at(f,i)),C_I(func_cvec_at(f,i)));
    }
    if(i<(func_cvec_size(f))-1) printf(" ");
  }
  printf("]");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Construct cvec p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_cvec_p_new(f);
 @endcode
 @see func_cvec_p_del()
 @else
 @brief 複素ベクトル・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_cvec_p_new(f);
 @endcode
 @see func_cvec_p_del()
 @endif
 */
void func_cvec_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_cvec_p_del(f); }
  f->ptype=FUNC_P_CVEC;
  f->p.mem=malloc(sizeof(func_cvec_struct));
  f->p.cvec->n=0;
  f->p.cvec->x=NULL;
}

/**
 @if en
 @brief Symbolic expressions: cvec p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_cvec_p_del(f);
 @endcode
 @see func_ptype(), cvec_free()
 @else
 @brief 数式処理の複素ベクトル・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cvec_p_del(f);
 @endcode
 @see func_ptype(), cvec_free()
 @endif
 */
void func_cvec_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_CVEC){ FUNC_ERROR_ARG1("func_cvec_p_del",f); }
  if(f->p.cvec!=NULL){
    f->p.cvec->x=cvec_free(f->p.cvec->n,f->p.cvec->x);
    free(f->p.cvec);
    f->p.cvec=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: cvec p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_cvec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_cvec_p_del(), cvec_allocate_clone_cvec()
 @else
 @brief 数式処理の複素ベクトル・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cvec_p_clone(f, g);
 @endcode
 @see func_ptype(), func_cvec_p_del(), cvec_allocate_clone_cvec()
 @endif
 */
void func_cvec_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_CVEC){ FUNC_ERROR_ARG2("func_cvec_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_cvec_p_del(f); }
  f->ptype=FUNC_P_CVEC;
  f->p.mem=malloc(sizeof(func_cvec_struct));
  f->p.cvec->n=g->p.cvec->n;
  f->p.cvec->x=cvec_allocate_clone_cvec(g->p.cvec->n,g->p.cvec->x);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cvec p resize.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_cvec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_cvec_p_new(), cvec_free(), cvec_allocate()
 @else
 @brief 数式処理の複素ベクトル・付加データ・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_cvec_p_resize(f, n);
 @endcode
 @see func_ptype(), func_cvec_p_new(), cvec_free(), cvec_allocate()
 @endif
 */
void func_cvec_p_resize(func_t *f, int n)
{
  if(func_ptype(f)!=FUNC_P_CVEC){ FUNC_ERROR_ARG1("func_cvec_p_resize",f); }
  if(f->p.cvec==NULL){ func_cvec_p_new(f); }
  if(n>0){
    f->p.cvec->x=cvec_free(f->p.cvec->n,f->p.cvec->x);
    f->p.cvec->n=n;
    f->p.cvec->x=(cmulti**)cvec_allocate(n);
  }
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cvec.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_cvec(n);
 @endcode
 @see func_new(), func_cvec_p_resize()
 @else
 @brief 数式処理の複素ベクトル。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_cvec(n);
 @endcode
 @see func_new(), func_cvec_p_resize()
 @endif
 */
func_t *func_cvec(int n)
{
  func_t *f=NULL;
  f=func_new("cvec");
  func_cvec_p_resize(f,n);
  return f;
}

/**
 @if en
 @brief Compare cvec operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `cvec_cmp(f->p.cvec->n,f->p.cvec->x,g->p.cvec->n,g->p.cvec->x)`.
 @code{.c}
 int result = func_cvec_cmp(f, g);
 @endcode
 @see func_is()
 @else
 @brief 複素ベクトルを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `cvec_cmp(f->p.cvec->n,f->p.cvec->x,g->p.cvec->n,g->p.cvec->x)`。
 @code{.c}
 int result = func_cvec_cmp(f, g);
 @endcode
 @see func_is()
 @endif
 */
int func_cvec_cmp(func_t *f, func_t *g)
{
  if(!func_is(f,"cvec") || !func_is(g,"cvec")){ FUNC_ERROR_ARG2("func_cvec_cmp",f,g); }
  return cvec_cmp(f->p.cvec->n,f->p.cvec->x,g->p.cvec->n,g->p.cvec->x);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cvec size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cvec->n`.
 @code{.c}
 int result = func_cvec_size(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素ベクトル・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cvec->n`。
 @code{.c}
 int result = func_cvec_size(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_cvec_size(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CVEC || f->p.cvec==NULL){ FUNC_ERROR_ARG1("func_cvec_size",f); }
  return f->p.cvec->n;
}

/**
 @if en
 @brief Symbolic expressions: cvec at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed cmulti *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cvec->x[i]`.
 @code{.c}
 cmulti * result = func_cvec_at(f, i);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の複素ベクトル・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用する cmulti *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cvec->x[i]`。
 @code{.c}
 cmulti * result = func_cvec_at(f, i);
 @endcode
 @see func_ptype()
 @endif
 */
cmulti *func_cvec_at(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CVEC || f->p.cvec==NULL || f->p.cvec->x==NULL || i<0 || i>=f->p.cvec->n){ FUNC_ERROR_ARG1("func_cvec_at",f); }  
  return f->p.cvec->x[i];
}

/**
 @if en
 @brief Access the cvec payload.
 @param[in] f Expression node f.
 @return Borrowed cmulti **. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.cvec->x`.
 @code{.c}
 cmulti ** result = func_cvec_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 複素ベクトルの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する cmulti **。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.cvec->x`。
 @code{.c}
 cmulti ** result = func_cvec_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
cmulti **func_cvec_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_CVEC || f->p.cvec==NULL){ FUNC_ERROR_ARG1("func_cvec_p",f); }
  return f->p.cvec->x;
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: cvec get.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Return expressions include `func_complex_cmulti(func_cvec_at(f,i))`.
 @code{.c}
 func_t * result = func_cvec_get(f, i);
 @endcode
 @see func_cvec_at()
 @else
 @brief 数式処理の複素ベクトル・取得。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 戻り式の例は `func_complex_cmulti(func_cvec_at(f,i))`。
 @code{.c}
 func_t * result = func_cvec_get(f, i);
 @endcode
 @see func_cvec_at()
 @endif
 */
func_t *func_cvec_get(func_t *f, int i)
{
  return func_complex_cmulti(func_cvec_at(f,i));
}

/**
 @if en
 @brief Symbolic expressions: cvec set.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_cvec_set(f, i, g);
 @endcode
 @see func_ptype(), func_evalf(), func_is_real(), cset_r(), func_cvec_at()
 @else
 @brief 数式処理の複素ベクトル・設定。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_cvec_set(f, i, g);
 @endcode
 @see func_ptype(), func_evalf(), func_is_real(), cset_r(), func_cvec_at()
 @endif
 */
void func_cvec_set(func_t *f, int i, func_t *g)
{
  func_t *a=NULL;
  if(f==NULL || func_ptype(f)!=FUNC_P_CVEC || f->p.rvec==NULL || i<0 || i>=f->p.rvec->n){ FUNC_ERROR_ARG2("func_cvec_set",f,g); }
  a=func_evalf(FR(g));
  if(func_is_real(a))        { cset_r(func_cvec_at(f,i),func_real_p(a)); }
  else if(func_is_complex(a)){ cset_c  (func_cvec_at(f,i),func_complex_p(a)); }
  else                       { FUNC_ERROR_ARG2("func_cvec_set",f,g); }
  a=func_del(a);
}

//EOF
