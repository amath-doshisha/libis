/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"

#define FR(F) (libis_func_retain(F))

/////////////////////////////////////////////////////////////////////////////////////

int __func_mono_order=FUNC_MONO_GRLEX;

/**
 @if en
 @brief Select the order for comparing monomials.
 @param[in] order FUNC_MONO_LEX, FUNC_MONO_GRLEX or FUNC_MONO_GREVLEX.
 @details No return value.
 @code{.c}
 libis_func_set_mono_order(order);
 @endcode
 @see func_cmp.c
 @else
 @brief 単項式の比較に使う順序を設定する。
 @param[in] order FUNC_MONO_LEX、FUNC_MONO_GRLEX、FUNC_MONO_GREVLEX のいずれか。
 @details 戻り値なし。
 @code{.c}
 libis_func_set_mono_order(order);
 @endcode
 @see func_cmp.c
 @endif
 */
void libis_func_set_mono_order(int order)
{
  __func_mono_order=order;
}

/**
 @if en
 @brief Return the selected monomial order.
 @return Current order, initially FUNC_MONO_GRLEX.
 @code{.c}
 int result = libis_func_get_mono_order();
 @endcode
 @see func_cmp.c
 @else
 @brief 単項式の比較に使う順序を返す。
 @return 現在の順序。初期値は FUNC_MONO_GRLEX。
 @code{.c}
 int result = libis_func_get_mono_order();
 @endcode
 @see func_cmp.c
 @endif
 */
int libis_func_get_mono_order(void)
{
  return __func_mono_order;
}

/////////////////////////////////////////////////////////////////////////////////////

// f <=> g
/**
 @if en
 @brief Compare two expression nodes.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Negative, zero or positive when f precedes, compares equal to or follows g. NULL precedes all non-null nodes.
 @details Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 int result = libis_func_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_is_number(), libis_func_is_var()
 @else
 @brief 式ノードを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 式の順序で f が g より前なら負、等しければ 0、後なら正。NULL はどの非 NULL ノードよりも前とする。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 int result = libis_func_cmp(f, g);
 @endcode
 @see libis_func_in_bigint(), libis_func_in_real(), libis_func_in_complex(), libis_func_is_number(), libis_func_is_var()
 @endif
 */
int libis_func_cmp(func_t *f, func_t *g)
{
  func_cmp_t *cmp1=NULL,*cmp2=NULL;
  func_t *a=NULL,*b=NULL;
  int i,j,value;
  // definite
  if     (f==NULL && g==NULL){ return  0; } // f=g
  else if(f==NULL)           { return -1; } // f<g
  else if(g==NULL)           { return +1; } // f>g
  else if(libis_func_in_bigint(f)  && libis_func_in_bigint(g)) { return libis_func_bigint_cmp(f,g); }
  else if(libis_func_in_real(f)    && libis_func_in_real(g))   { return libis_func_real_cmp(f,g); }
  else if(libis_func_in_complex(f) && libis_func_in_complex(g)){ return libis_func_complex_cmp(f,g); }
  else if(libis_func_is_number(f)  && libis_func_is_number(g)) { return libis_func_number_cmp(f,g); }
  else if(libis_func_is_var(f)     && libis_func_is_var(g))    { return libis_func_var_cmp(f,g); }
  // split mul
  a=libis_func_get_split_part(f);
  b=libis_func_get_split_part(g);
  if(a!=NULL && b!=NULL && (a!=f || b!=g)){
    value=libis_func_cmp(a,b);
    if(value){ return value; }
    a=libis_func_get_number_part(f); if(a==NULL){ a=libis_func_one(); }else{ FR(a); }
    b=libis_func_get_number_part(g); if(b==NULL){ b=libis_func_one(); }else{ FR(b); }
    value=libis_func_cmp(a,b);
    a=libis_func_del(a);
    b=libis_func_del(b);
    return value;
  }
  // op
  value=libis_char_cmp(libis_func_op(f),libis_func_op(g));
  if(value){
    i=libis_func_find_order(f);
    j=libis_func_find_order(g);
    if(i<j){ return -1; } // f<g
    if(i>j){ return +1; } // f>g
    return value;         // f<g, f>g
  }
  // p
  cmp1=libis_func_find_p_cmp(f);
  cmp2=libis_func_find_p_cmp(g);
  if(cmp1!=cmp2){ FUNC_ERROR_ARG2("libis_func_cmp",f,g); }
  if(cmp1!=NULL){
    value=cmp1(f,g);
    if(value){ return value; } // f<g, f>g
  }
  // args
  if(libis_func_find_amax(f) && libis_func_find_amax(g)){
    for(i=0; i<MIN2(libis_func_asize(f),libis_func_asize(g)); i++){
      value=libis_func_cmp(libis_func_aget(f,i),libis_func_aget(g,i));
      if(value){ return value; } // f<g or f>g
    }
    if     (libis_func_asize(f)<libis_func_asize(g)) { return -1; } // f<g
    else if(libis_func_asize(f)>libis_func_asize(g)) { return +1; } // f>g
  }
  // f=g
  return 0;
}

///////////////////////////////////////////////////////////////////////////////////////

// f<g ?
/**
 @if en
 @brief Test `f < g` in expression order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if the comparison holds, 0 otherwise.
 @code{.c}
 int result = libis_func_lt(f, g);
 @endcode
 @see func_cmp.c
 @else
 @brief 式の順序で `f < g` が成立するかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 比較条件を満たせば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_lt(f, g);
 @endcode
 @see func_cmp.c
 @endif
 */
int libis_func_lt(func_t *f, func_t *g)
{
  return libis_func_cmp(f,g)<0;
}

// f<=g ?
/**
 @if en
 @brief Test `f <= g` in expression order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if the comparison holds, 0 otherwise.
 @code{.c}
 int result = libis_func_le(f, g);
 @endcode
 @see func_cmp.c
 @else
 @brief 式の順序で `f <= g` が成立するかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 比較条件を満たせば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_le(f, g);
 @endcode
 @see func_cmp.c
 @endif
 */
int libis_func_le(func_t *f, func_t *g)
{
  return libis_func_cmp(f,g)<=0;
}

// f<g ?
/**
 @if en
 @brief Test `f > g` in expression order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if the comparison holds, 0 otherwise.
 @code{.c}
 int result = libis_func_gt(f, g);
 @endcode
 @see func_cmp.c
 @else
 @brief 式の順序で `f > g` が成立するかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 比較条件を満たせば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_gt(f, g);
 @endcode
 @see func_cmp.c
 @endif
 */
int libis_func_gt(func_t *f, func_t *g)
{
  return libis_func_cmp(f,g)>0;
}

// f<=g ?
/**
 @if en
 @brief Test `f >= g` in expression order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if the comparison holds, 0 otherwise.
 @code{.c}
 int result = libis_func_ge(f, g);
 @endcode
 @see func_cmp.c
 @else
 @brief 式の順序で `f >= g` が成立するかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 比較条件を満たせば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_ge(f, g);
 @endcode
 @see func_cmp.c
 @endif
 */
int libis_func_ge(func_t *f, func_t *g)
{
  return libis_func_cmp(f,g)>=0;
}

//EOF
