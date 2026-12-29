/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include "libis_storage.h"
#include "is_array.h"
#include "is_strings.h"
#include "is_svec.h"
#include "is_ivec.h"
#include "is_dvec.h"
#include "is_zvec.h"
#include "is_rvec.h"
#include "is_cvec.h"
#include "is_rsolve.h"
#include "is_csolve.h"
#include "is_irsolve.h"
#include "is_icsolve.h"
#include "is_irmulti.h"
#include "is_icmulti.h"
#include "is_irvec.h"
#include "is_icvec.h"
#include "is_imat.h"
#include "is_dmat.h"
#include "is_zmat.h"
#include "is_rmat.h"
#include "is_cmat.h"
#include "is_irmat.h"
#include "is_icmat.h"
#include "is_reig.h"
#include "is_ceig.h"
#include "is_reig_hqr.h"
#include "is_ceig_hqr.h"

/**
 @file  array.c
 @if en
 @brief Array storage and operations.
 @details Types a, s and i store arrays, strings and integers. Types d and z
 store double real and complex values. Types r and c use multiprecision.
 Types R and C store real and complex intervals using two endpoint arrays.
 @else
 @brief 配列の格納形式と演算。
 @details a は配列、s は文字列、i は整数。d と z は倍精度実数と倍精度複素数、
 r と c は多倍長実数と多倍長複素数。R と C は実区間と複素区間で、両端点を別々に格納する。
 @endif
 */


/** @name array型のメモリ割当に関する関数 */
/** @{ */

/**
 @brief array型のメモリ割当
 */
static void *array_storage(int type,int n)
{
  switch(type){
  case 'r': case 'R': return libis_try_reals(n,mpfr_get_default_prec(),NULL);
  case 'c': case 'C': return libis_try_complexes(n,mpfr_get_default_prec(),NULL,NULL);
  case 'a': return calloc((size_t)n,sizeof(array *));
  case 's': return calloc((size_t)n,sizeof(char *));
  case 'i': return calloc((size_t)n,sizeof(int));
  case 'd': return calloc((size_t)n,sizeof(double));
  case 'z': return calloc((size_t)n,sizeof(dcomplex));
  default: return NULL;
  }
}

/**
 @if en
 @brief Allocate an array. Rank zero gives empty storage. Missing or nonpositive extents are stored as zero.
 @param[in] type Array type code.
 @param[in] ndim Rank.
 @param[in] dim Axis lengths, ndim entries.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine. Failure path: LIBIS_FAIL.
 @code{.c}
 array * result = libis_array_allocate(type, ndim, dim);
 @endcode
 @see libis_array_type_check(), libis_array_free()
 @else
 @brief 型と形状を指定して配列を確保。0 次元は空配列。dim が NULL の場合や正でない軸長は 0 とする。
 @param[in] type 配列の型記号。
 @param[in] ndim 次元数。
 @param[in] dim ndim 個の軸長。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 array * result = libis_array_allocate(type, ndim, dim);
 @endcode
 @see libis_array_type_check(), libis_array_free()
 @endif
 */
array *libis_array_allocate(int type, int ndim, int *dim)
{
  if(!libis_array_type_check(type) || ndim<0 || (size_t)ndim>SIZE_MAX/sizeof(int)) LIBIS_FAIL();
  array *x=calloc(1,sizeof *x);
  if(!x) LIBIS_FAIL();
  ARRAY_TYPE(x)=type;
  ARRAY_NDIM(x)=ndim;
  if(!ndim) return x;
  ARRAY_DIM_P(x)=malloc((size_t)ndim*sizeof(int));
  ARRAY_LD_P(x)=malloc((size_t)ndim*sizeof(int));
  if(!ARRAY_DIM_P(x) || !ARRAY_LD_P(x)) goto fail;
  int size=1;
  for(int i=0;i<ndim;i++){
    int d=dim && dim[i]>0 ? dim[i] : 0;
    if(d && size>INT_MAX/d) goto fail;
    size*=d;
    ARRAY_DIM_P(x)[i]=d;
    ARRAY_LD_P(x)[i]=size;
  }
  ARRAY_SIZE(x)=size;
  if(!size) return x;
  ARRAY_P0(x)=array_storage(type,size);
  if(!ARRAY_P0(x)) goto fail;
  if(type=='R' || type=='C'){
    ARRAY_P1(x)=array_storage(type,size);
    if(!ARRAY_P1(x)) goto fail;
  }
  return x;
fail:
  libis_array_free(x);
  LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate one element with shape [1].
 @param[in] type Array type code.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_allocate_scalar(type);
 @endcode
 @see array.c
 @else
 @brief 形状 [1] のスカラーを確保。
 @param[in] type 配列の型記号。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_allocate_scalar(type);
 @endcode
 @see array.c
 @endif
 */
array *libis_array_allocate_scalar(int type)
{
  int dim[]={1};
  return libis_array_allocate(type,1,dim);
}

/**
 @if en
 @brief Release the array and its element storage.
 @param[in] x Transfer ownership for release.
 @return NULL.
 @details All aliases become invalid. No rounding.
 @code{.c}
 array * result = libis_array_free(x);
 @endcode
 @see libis_avec_free(), libis_svec_free(), libis_ivec_free(), libis_dvec_free(), libis_zvec_free()
 @else
 @brief 要素領域と配列を解放。
 @param[in] x 解放する配列の所有権を渡す。
 @return NULL。
 @details 別名参照は無効になる。丸めなし。
 @code{.c}
 array * result = libis_array_free(x);
 @endcode
 @see libis_avec_free(), libis_svec_free(), libis_ivec_free(), libis_dvec_free(), libis_zvec_free()
 @endif
 */
array *libis_array_free(array *x)
{
  if(x==NULL){ return NULL; }
  if(ARRAY_TYPE(x)=='a'){ ARRAY_P0(x)=libis_avec_free(ARRAY_SIZE(x),ARRAY_P0_A(x)); }
  if(ARRAY_TYPE(x)=='s'){ ARRAY_P0(x)=libis_svec_free(ARRAY_SIZE(x),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ ARRAY_P0(x)=libis_ivec_free(ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ ARRAY_P0(x)=libis_dvec_free(ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ ARRAY_P0(x)=libis_zvec_free(ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ ARRAY_P0(x)=libis_rvec_free(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ ARRAY_P0(x)=libis_cvec_free(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ ARRAY_P0(x)=libis_rvec_free(ARRAY_SIZE(x),ARRAY_P0_R(x)); ARRAY_P1(x)=libis_rvec_free(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ ARRAY_P0(x)=libis_cvec_free(ARRAY_SIZE(x),ARRAY_P0_C(x)); ARRAY_P1(x)=libis_cvec_free(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
  ARRAY_LD_P(x)=libis_ivec_free(ARRAY_LD_P(x));
  ARRAY_DIM_P(x)=libis_ivec_free(ARRAY_DIM_P(x));
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief Allocate an array of n array pointers.
 @param[in] n Pointer count.
 @return Release the owned pointer vector with libis_avec_free().
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 array ** result = libis_avec_allocate(n);
 @endcode
 @see array.c
 @else
 @brief 配列ポインタ n 個を確保。
 @param[in] n ポインタ数。
 @return 返されたポインタ列は libis_avec_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 array ** result = libis_avec_allocate(n);
 @endcode
 @see array.c
 @endif
 */
array **libis_avec_allocate(int n)
{  
  int i;
  array **x=NULL;
  x=libis_checked_storage(1,n,sizeof(array*));
  for(i=0; i<n; i++){ x[i]=NULL; }
  return x;
}

/**
 @if en
 @brief Release the entries and pointer storage.
 @param[in] n Pointer count.
 @param[in] x Transfer ownership for release.
 @return NULL.
 @details All aliases become invalid. No rounding.
 @code{.c}
 array ** result = libis_avec_free(n, x);
 @endcode
 @see libis_array_free()
 @else
 @brief 配列群とポインタ領域を解放。
 @param[in] n ポインタ数。
 @param[in] x 解放する配列の所有権を渡す。
 @return NULL。
 @details 別名参照は無効になる。丸めなし。
 @code{.c}
 array ** result = libis_avec_free(n, x);
 @endcode
 @see libis_array_free()
 @endif
 */
array **libis_avec_free(int n, array **x)
{  
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){
    if(x[i]!=NULL){  x[i]=libis_array_free(x[i]); }
  }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief Copy elements into new storage of the same shape.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Multiprecision destinations use the default precision. Interval endpoints round outward. Nested arrays are copied recursively.
 @code{.c}
 array * result = libis_array_copy(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec()
 @else
 @brief 同じ形状の新規領域に要素をコピー。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 多倍長の複製先には既定精度を用いる。区間の端点は外向きに丸める。入れ子の配列は再帰的にコピーする。
 @code{.c}
 array * result = libis_array_copy(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec()
 @endif
 */
array *libis_array_copy(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate(ARRAY_TYPE(x),ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(y)=='a'){
    for(int i=0;i<ARRAY_SIZE(y);i++) ARRAY_AVEC(y,i)=libis_array_copy(ARRAY_AVEC(x,i));
  }
  if(ARRAY_TYPE(y)=='s'){ libis_svec_copy(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(y)=='i'){ libis_ivec_copy(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(y)=='d'){ libis_dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(y)=='z'){ libis_zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(y)=='r'){ libis_rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(y)=='c'){ libis_cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(y)=='R'){ libis_irvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(y)=='C'){ libis_icvec_copy_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Duplicate the array, cloning multiprecision entries.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_clone(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec()
 @else
 @brief 多倍長要素の精度も含め配列を複製。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_clone(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec()
 @endif
 */
array *libis_array_clone(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate(ARRAY_TYPE(x),ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(y)=='a'){
    for(int i=0;i<ARRAY_SIZE(y);i++) ARRAY_AVEC(y,i)=libis_array_clone(ARRAY_AVEC(x,i));
  }
  if(ARRAY_TYPE(y)=='s'){ libis_svec_copy (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(y)=='i'){ libis_ivec_copy (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(y)=='d'){ libis_dvec_copy_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(y)=='z'){ libis_zvec_copy_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(y)=='r'){ libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(y)=='c'){ libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(y)=='R'){ libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P1_R(y),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(y)=='C'){ libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P1_C(y),ARRAY_P1_C(x)); }
  return y;
}

/** @} */

///////////////////////////////////////////////

/** @name array型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Fill with y. For integers truncate toward zero, clamp to the int range and map NaN to zero.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @param[in] y Fill value.
 @details String elements use seven significant digits. Interval endpoints round outward. No return value.
 @code{.c}
 libis_array_set_all_d(x, y);
 @endcode
 @see libis_svec_set_all_d(), libis_ivec_set_all(), libis_dvec_set_all_d(), libis_zvec_set_all_d(), libis_rvec_set_all_d()
 @else
 @brief y で埋める。整数型では小数部を捨て、範囲外は int の両限界値、NaN は 0 とする。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @param[in] y 設定値。
 @details 文字列は有効数字 7 桁で変換する。区間の端点は外向きに丸める。戻り値なし。
 @code{.c}
 libis_array_set_all_d(x, y);
 @endcode
 @see libis_svec_set_all_d(), libis_ivec_set_all(), libis_dvec_set_all_d(), libis_zvec_set_all_d(), libis_rvec_set_all_d()
 @endif
 */
void libis_array_set_all_d(array *x, double y)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_all_d(ARRAY_AVEC(x,i),y); } }
  else if(ARRAY_TYPE(x)=='s'){ libis_svec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_S(x),y,"%.7g"); }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_all  (ARRAY_SIZE(x),ARRAY_P0_I(x),libis_int_from_double(y)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_all_d  (ARRAY_SIZE(x),ARRAY_P0_D(x),y); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_Z(x),y); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_R(x),y); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_C(x),y); }
  else if(ARRAY_TYPE(x)=='R'){
    for(i=0;i<ARRAY_SIZE(x);i++) libis_irset_d(ARRAY_RVEC0(x,i),ARRAY_RVEC1(x,i),y,y);
  }
  else if(ARRAY_TYPE(x)=='C'){
    for(i=0;i<ARRAY_SIZE(x);i++) libis_icset_d(ARRAY_CVEC0(x,i),ARRAY_CVEC1(x,i),y,y);
  }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_zeros(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_zeros(), libis_dvec_set_zeros(), libis_zvec_set_zeros(), libis_rvec_set_zeros()
 @else
 @brief ゼロで埋める。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_zeros(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_zeros(), libis_dvec_set_zeros(), libis_zvec_set_zeros(), libis_rvec_set_zeros()
 @endif
 */
void libis_array_set_zeros(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_zeros(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ libis_svec_set_all  (ARRAY_SIZE(x),ARRAY_P0_S(x),"0"); }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ libis_rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_R(x)); libis_rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ libis_cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_C(x)); libis_cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Fill with ones.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_ones(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_ones(), libis_dvec_set_ones(), libis_zvec_set_ones(), libis_rvec_set_ones()
 @else
 @brief 1 で埋める。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_ones(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_ones(), libis_dvec_set_ones(), libis_zvec_set_ones(), libis_rvec_set_ones()
 @endif
 */
void libis_array_set_ones(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_ones(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ libis_svec_set_all (ARRAY_SIZE(x),ARRAY_P0_S(x),"1"); }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_ones(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ libis_rvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_R(x)); libis_rvec_set_ones(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ libis_cvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_C(x)); libis_cvec_set_ones(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Set NaN, using zero for integers.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_nan(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_zeros(), libis_dvec_set_nan(), libis_zvec_set_nan(), libis_rvec_set_nan()
 @else
 @brief NaN を設定。整数には 0 を設定する。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_nan(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_zeros(), libis_dvec_set_nan(), libis_zvec_set_nan(), libis_rvec_set_nan()
 @endif
 */
void libis_array_set_nan(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_nan(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ libis_svec_set_all  (ARRAY_SIZE(x),ARRAY_P0_S(x),"NaN"); }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ libis_rvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_R(x)); libis_rvec_set_nan(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ libis_cvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_C(x)); libis_cvec_set_nan(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Set positive infinity, using INT_MAX for integers.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_inf(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_all(), libis_dvec_set_inf(), libis_zvec_set_inf(), libis_rvec_set_inf()
 @else
 @brief 正の無限大を設定。整数には INT_MAX を設定する。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_inf(x);
 @endcode
 @see libis_svec_set_all(), libis_ivec_set_all(), libis_dvec_set_inf(), libis_zvec_set_inf(), libis_rvec_set_inf()
 @endif
 */
void libis_array_set_inf(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_inf(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ libis_svec_set_all(ARRAY_SIZE(x),ARRAY_P0_S(x),"Inf"); }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_all(ARRAY_SIZE(x),ARRAY_P0_I(x),INT_MAX); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_D(x),1); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_Z(x),1,1); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_R(x),1); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_C(x),1,1); }
  else if(ARRAY_TYPE(x)=='R'){ libis_rvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_R(x),1); libis_rvec_set_inf(ARRAY_SIZE(x),ARRAY_P1_R(x),1); }
  else if(ARRAY_TYPE(x)=='C'){ libis_cvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_C(x),1,1); libis_cvec_set_inf(ARRAY_SIZE(x),ARRAY_P1_C(x),1,1); }
}

/**
 @if en
 @brief Generate random entries between a0 and a1. Integer and string arrays use truncated, clamped integer bounds with NaN mapped to zero.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @param[in] a0 Start.
 @param[in] a1 End.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_rand(x, a0, a1);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_set_rand(), libis_svec_set_ivec(), libis_ivec_free(), libis_dvec_set_rand()
 @else
 @brief a0 と a1 の間で乱数を生成。整数・文字列では両端の小数部を捨て、int の範囲に制限し、NaN は 0 とする。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @param[in] a0 始点。
 @param[in] a1 終点。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_rand(x, a0, a1);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_set_rand(), libis_svec_set_ivec(), libis_ivec_free(), libis_dvec_set_rand()
 @endif
 */
void libis_array_set_rand(array *x, double a0, double a1)
{
  int i,*y=NULL;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_rand(ARRAY_AVEC(x,i),a0,a1); } }
  else if(ARRAY_TYPE(x)=='s'){
    y=libis_ivec_allocate(ARRAY_SIZE(x));
    libis_ivec_set_rand(ARRAY_SIZE(x),y,libis_int_from_double(a0),libis_int_from_double(a1));
    libis_svec_set_ivec(ARRAY_SIZE(x),ARRAY_P0_S(x),y);
    y=libis_ivec_free(y);
  }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_rand(ARRAY_SIZE(x),ARRAY_P0_I(x),libis_int_from_double(a0),libis_int_from_double(a1)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_D(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_Z(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_R(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_C(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='R'){ libis_rvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_R(x),a1-a0,a0); libis_rvec_copy_rvec(ARRAY_SIZE(x),ARRAY_P1_R(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ libis_cvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_C(x),a1-a0,a0); libis_cvec_copy_cvec(ARRAY_SIZE(x),ARRAY_P1_C(x),ARRAY_P0_C(x)); }
}

/**
 @if en
 @brief Fill each array with zero-based linear indices. Round interval endpoints outward.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_grid(x);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_set_grid(), libis_svec_set_ivec(), libis_ivec_free(), libis_dvec_set_grid()
 @else
 @brief 各配列を 0 始まりの線形添字で埋める。区間の端点は外向きに丸める。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_grid(x);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_set_grid(), libis_svec_set_ivec(), libis_ivec_free(), libis_dvec_set_grid()
 @endif
 */
void libis_array_set_grid(array *x)
{
  int i,*y=NULL;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ libis_array_set_grid(ARRAY_AVEC(x,i)); } }
  if(ARRAY_TYPE(x)=='s'){
    y=libis_ivec_allocate(ARRAY_SIZE(x));
    libis_ivec_set_grid(ARRAY_SIZE(x),y);
    libis_svec_set_ivec(ARRAY_SIZE(x),ARRAY_P0_S(x),y);
    y=libis_ivec_free(y);
  }
  else if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_grid(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ libis_dvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ libis_zvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ libis_rvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ libis_cvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){
    for(i=0;i<ARRAY_SIZE(x);i++) libis_irset_d(ARRAY_RVEC0(x,i),ARRAY_RVEC1(x,i),i,i);
  }
  else if(ARRAY_TYPE(x)=='C'){
    for(i=0;i<ARRAY_SIZE(x);i++) libis_icset_d(ARRAY_CVEC0(x,i),ARRAY_CVEC1(x,i),i,i);
  }
}


/**
 @if en
 @brief Set ones on the diagonal and zeros elsewhere for numeric matrices. Other inputs are unchanged.
 @param[in,out] x Array to fill in place. NULL is ignored.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_set_eye(x);
 @endcode
 @see libis_array_is_matrix(), libis_rmat_set_eye(), libis_cmat_set_eye()
 @else
 @brief 数値行列の対角を 1、残りを 0 に設定。ほかの入力は変更しない。
 @param[in,out] x 値を書き込む配列。NULL なら何もしない。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_set_eye(x);
 @endcode
 @see libis_array_is_matrix(), libis_rmat_set_eye(), libis_cmat_set_eye()
 @endif
 */
void libis_array_set_eye(array *x)
{
  if(x==NULL){ return; }
  if(libis_array_is_matrix(x)){
    if(ARRAY_TYPE(x)=='i'){ libis_imat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_I(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='d'){ libis_dmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_D(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='z'){ libis_zmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_Z(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='r'){ libis_rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='c'){ libis_cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='R'){ libis_rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x),ARRAY_LD0(x)); libis_rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P1_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='C'){ libis_cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x),ARRAY_LD0(x)); libis_cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P1_C(x),ARRAY_LD0(x)); }
  }
}

/** @} */

///////////////////////////////////////////////

/** @name array型の型確認に関する関数 */
/** @{ */

/**
 @if en
 @brief Recognize type codes a, s, i, d, z, r, c, R and C.
 @param[in] type Array type code.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_type_check(type);
 @endcode
 @see array.c
 @else
 @brief 型記号 a, s, i, d, z, r, c, R, C の判定。
 @param[in] type 配列の型記号。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_type_check(type);
 @endcode
 @see array.c
 @endif
 */
int libis_array_type_check(int type)
{
  return (type=='a' || type=='s' || type=='i' || type=='d' || type=='z' || type=='r' || type=='c' || type=='R' || type=='C');
}

/**
 @if en
 @brief Test for NULL, nonpositive size or rank, or missing storage.
 @param[in] x Borrowed input array x.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_is_empty(x);
 @endcode
 @see array.c
 @else
 @brief NULL、次元数・要素数の非正値、格納領域の欠落を判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_is_empty(x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_is_empty(array *x)
{
  return (x==NULL || ARRAY_NDIM(x)<=0 || ARRAY_SIZE(x)<=0 || ARRAY_DIM_P(x)==NULL || ARRAY_LD_P(x)==NULL || ARRAY_P0(x)==NULL);
}

/*
 @brief array型は同じサイズかの判定．
 */
/**
 @if en
 @brief Compare axis lengths through the larger rank.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return 1 on a match, 0 otherwise. NULL never matches. Rank zero matches only rank zero.
 @details Missing trailing axes have length one. Both arrays remain caller-owned.
 @code{.c}
 int result = libis_array_same_dim_check(x, y);
 @endcode
 @see array.c
 @else
 @brief 大きい方の次元数まで各軸長を比較。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 一致なら 1、それ以外は 0。NULL は不一致。0 次元は 0 次元同士だけ一致。
 @details 不足する末尾の軸は長さ 1 として扱う。両配列の所有権は呼出側に残る。
 @code{.c}
 int result = libis_array_same_dim_check(x, y);
 @endcode
 @see array.c
 @endif
 */
int libis_array_same_dim_check(array *x, array *y)
{
  int n,i;
  if(!x || !y) return 0;
  if(!ARRAY_NDIM(x) || !ARRAY_NDIM(y)) return ARRAY_NDIM(x)==ARRAY_NDIM(y);
  n=MAX2(ARRAY_NDIM(x),ARRAY_NDIM(y));
  for(i=0; i<n; i++){ if(ARRAY_DIM(x,i)!=ARRAY_DIM(y,i)){ return 0; } }
  return 1;
}

/*
 @brief array型は実質上のサイズの取得（サイズ1を無視する）．
 */
/**
 @if en
 @brief Count dimensions after dropping trailing singleton axes.
 @param[in] x Borrowed input array x.
 @return Effective rank, zero for NULL or all singleton axes.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_get_ndim(x);
 @endcode
 @see array.c
 @else
 @brief 末尾の長さ 1 の軸を除いた次元数。
 @param[in] x 呼出側所有の入力配列 x。
 @return 実効次元数。NULL または全軸長が 1 なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_get_ndim(x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_get_ndim(array *x)
{
  int i;
  if(x==NULL){ return 0; }
  for(i=ARRAY_NDIM(x)-1; i>=0; i--){
    if(ARRAY_DIM(x,i)!=1){ return i+1; }
  }
  return 0;
}

/*
 @brief array型のxはyの部分集合であるかの判定．返値は部分集合の次元．
 */
/**
 @if en
 @brief Count matching leading axes if all remaining axes of x are singleton.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Matching prefix length up to the effective rank of y. Zero if either input is NULL or x has a nonsingleton axis after the prefix.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_get_subdim(x, y);
 @endcode
 @see libis_array_get_ndim()
 @else
 @brief x の残りの軸長がすべて 1 の場合に先頭の一致軸数を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return y の実効次元数を上限とした先頭の一致軸数。入力が NULL または x の残りの軸に長さ 1 以外がある場合は 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_get_subdim(x, y);
 @endcode
 @see libis_array_get_ndim()
 @endif
 */
int libis_array_get_subdim(array *x, array *y)
{
  int k,i,n;
  if(x==NULL || y==NULL){ return 0; }
  n=libis_array_get_ndim(y);
  for(i=0; i<n; i++){
    if(ARRAY_DIM(x,i)!=ARRAY_DIM(y,i)){ break; }
  }
  k=i;
  for(i=k; k>0 && i<ARRAY_NDIM(x); i++){
    if(ARRAY_DIM(x,i)!=1){ k=0; }
  }
  return k;
}

/*
 @brief array型のxとyは互換性のあるサイズであるかの判定（サイズ1は無視する）．
 */
/**
 @if en
 @brief Test whether compared lengths agree or either is one. Consider as many axes as the larger of the two ranks.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return 1 on a match, 0 otherwise. NULL never matches. Rank zero matches only rank zero.
 @details Missing trailing axes have length one. Both arrays remain caller-owned.
 @code{.c}
 int result = libis_array_compatible_dim_check(x, y);
 @endcode
 @see array.c
 @else
 @brief 比較する各軸長が同じか一方が 1 かを判定。 両配列の次元数の大きい方まで各軸を調べる。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 一致なら 1、それ以外は 0。NULL は不一致。0 次元は 0 次元同士だけ一致。
 @details 不足する末尾の軸は長さ 1 として扱う。両配列の所有権は呼出側に残る。
 @code{.c}
 int result = libis_array_compatible_dim_check(x, y);
 @endcode
 @see array.c
 @endif
 */
int libis_array_compatible_dim_check(array * x, array *y)
{
  int i,n;
  if(!x || !y) return 0;
  if(!ARRAY_NDIM(x) || !ARRAY_NDIM(y)) return ARRAY_NDIM(x)==ARRAY_NDIM(y);
  n=MAX2(ARRAY_NDIM(x),ARRAY_NDIM(y));
  for(i=0; i<n; i++){
    if(ARRAY_DIM(x,i)!=ARRAY_DIM(y,i) && ARRAY_DIM(x,i)!=1 && ARRAY_DIM(y,i)!=1){ return 0; }
  }
  return 1;
}

/*
 @brief array型のxとyの両方が含まれる最小のサイズの取得．
 */
/**
 @if en
 @brief Take the larger extent on each compared axis. Consider as many axes as the larger of the two ranks.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned extents. Release with libis_ivec_free().
 @details Missing trailing axes have length one. Both arrays remain caller-owned.
 @code{.c}
 int * result = libis_array_get_inclusion_dim(x, y);
 @endcode
 @see libis_ivec_allocate()
 @else
 @brief 比較する各軸で長い方の寸法を選択。 両配列の次元数の大きい方まで各軸を調べる。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 呼出側所有の寸法列。libis_ivec_free() で解放する。
 @details 不足する末尾の軸は長さ 1 として扱う。両配列の所有権は呼出側に残る。
 @code{.c}
 int * result = libis_array_get_inclusion_dim(x, y);
 @endcode
 @see libis_ivec_allocate()
 @endif
 */
int *libis_array_get_inclusion_dim(array * x, array *y)
{
  int i,n,*dim=NULL;
  n=MAX2(ARRAY_NDIM(x),ARRAY_NDIM(y));
  dim=libis_ivec_allocate(n);
  for(i=0; i<n; i++){
    dim[i]=MAX2(ARRAY_DIM(x,i),ARRAY_DIM(y,i));
  }
  return dim;
}

/*
 @brief array型のxとyを数学的な演算をしたとき，両方が含まれるタイプの取得．
 */
/**
 @if en
 @brief Find a common type for two type codes.
 @param[in] x Type code.
 @param[in] y Type code.
 @return Type code or a hyphen if unsupported.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 char result = libis_array_get_inclusion_type(x, y);
 @endcode
 @see array.c
 @else
 @brief 二つの型記号の共通型を取得。
 @param[in] x 型記号。
 @param[in] y 型記号。
 @return 型記号。未対応ならハイフン。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 char result = libis_array_get_inclusion_type(x, y);
 @endcode
 @see array.c
 @endif
 */
char libis_array_get_inclusion_type(char x, char y)
{
  char z='-';
  if(x=='d' && y=='d'){ z='d'; }
  if(x=='d' && y=='z'){ z='z'; }
  if(x=='z' && y=='d'){ z='z'; }
  if(x=='z' && y=='z'){ z='z'; }
  if(x=='d' && y=='r'){ z='r'; }
  if(x=='z' && y=='r'){ z='c'; }
  if(x=='r' && y=='d'){ z='r'; }
  if(x=='r' && y=='z'){ z='c'; }
  if(x=='r' && y=='r'){ z='r'; }
  if(x=='d' && y=='c'){ z='c'; }
  if(x=='z' && y=='c'){ z='c'; }
  if(x=='r' && y=='c'){ z='c'; }
  if(x=='c' && y=='d'){ z='c'; }
  if(x=='c' && y=='z'){ z='c'; }
  if(x=='c' && y=='r'){ z='c'; }
  if(x=='c' && y=='c'){ z='c'; }
  if(x=='d' && y=='R'){ z='R'; }
  if(x=='z' && y=='R'){ z='C'; }
  if(x=='r' && y=='R'){ z='R'; }
  if(x=='c' && y=='R'){ z='C'; }
  if(x=='R' && y=='d'){ z='R'; }
  if(x=='R' && y=='z'){ z='C'; }
  if(x=='R' && y=='r'){ z='R'; }
  if(x=='R' && y=='c'){ z='C'; }
  if(x=='R' && y=='R'){ z='R'; }
  if(x=='d' && y=='C'){ z='C'; }
  if(x=='z' && y=='C'){ z='C'; }
  if(x=='r' && y=='C'){ z='C'; }
  if(x=='c' && y=='C'){ z='C'; }
  if(x=='R' && y=='C'){ z='C'; }
  if(x=='C' && y=='d'){ z='C'; }
  if(x=='C' && y=='z'){ z='C'; }
  if(x=='C' && y=='r'){ z='C'; }
  if(x=='C' && y=='c'){ z='C'; }
  if(x=='C' && y=='R'){ z='C'; }
  if(x=='C' && y=='C'){ z='C'; }
  return z;
}

/*
 @brief array型はスカラーであるかの判定．
 */
/**
 @if en
 @brief Require a nonempty array with length one on every axis.
 @param[in] x Borrowed input array x.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_is_scalar(x);
 @endcode
 @see array.c
 @else
 @brief 空でなく、全軸の長さが 1 かを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_is_scalar(x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_is_scalar(array *x)
{
  int i;
  if(libis_array_is_empty(x)){ return 0; }
  for(i=0; i<ARRAY_NDIM(x); i++){ if(ARRAY_DIM(x,i)!=1){ return 0; } }
  return 1;
}

/*
 @brief array型はベクトルであるかの判定．
 */
/**
 @if en
 @brief Test for a single axis, row or column, allowing trailing singleton axes.
 @param[in] x Borrowed input array x.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_is_vector(x);
 @endcode
 @see array.c
 @else
 @brief 末尾の長さ 1 の軸を許し、一次元・行・列ベクトルを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_is_vector(x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_is_vector(array *x)
{
  int i;
  if(x==NULL){ return 0; }
  if(ARRAY_NDIM(x)<=0){ return 0; }
  if(ARRAY_NDIM(x)==1){ return 1; }
  // ndim>=2
  if(ARRAY_NDIM(x)>=3){
    for(i=2; i<ARRAY_NDIM(x); i++){
      if(ARRAY_DIM(x,i)!=1){ return 0; }
    }
  }
  if(ARRAY_DIM(x,0)>1 && ARRAY_DIM(x,1)>1){ return 0; }
  return 1;
}

/*
 @brief array型は行列であるかの判定．
 */
/**
 @if en
 @brief Test for positive rank with all axes after the second of length one.
 @param[in] x Borrowed input array x.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_is_matrix(x);
 @endcode
 @see array.c
 @else
 @brief 次元数が正で第3軸以降がすべて長さ 1 かを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_is_matrix(x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_is_matrix(array *x)
{
  int i;
  if(x==NULL){ return 0; }
  if(ARRAY_NDIM(x)<=0){ return 0; }
  // ndim>=2
  if(ARRAY_NDIM(x)>=3){
    for(i=2; i<ARRAY_NDIM(x); i++){
      if(ARRAY_DIM(x,i)!=1){ return 0; }
    }
  }
  return 1;
}

/** @} */

///////////////////////////////////////////////

/** @name array型の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print array information, showing unset strings as NULL.
 @param[in] x Borrowed input array x.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_put(x);
 @endcode
 @see libis_ivec_put(), mpfr_printf()
 @else
 @brief 配列情報を表示。未設定の文字列は NULL と表示。
 @param[in] x 呼出側所有の入力配列 x。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_put(x);
 @endcode
 @see libis_ivec_put(), mpfr_printf()
 @endif
 */
void libis_array_put(array *x)
{
  int i;
  if(x==NULL){ printf("array_struct: NULL\n"); return; }
  printf("array_struct {\n");
  printf("  type: '%c'\n",ARRAY_TYPE(x));
  printf("  size: %d\n",ARRAY_SIZE(x));
  printf("  ndim: %d\n",ARRAY_NDIM(x));
  if(ARRAY_DIM_P(x)==NULL){ printf("  dim: NULL\n"); }
  else                    { printf("  dim: ["); libis_ivec_put(ARRAY_NDIM(x),ARRAY_DIM_P(x),","); printf("]\n"); }
  if(ARRAY_LD_P(x)==NULL){ printf("  LD: NULL\n"); }
  else                   { printf("  LD:  ["); libis_ivec_put(ARRAY_NDIM(x),ARRAY_LD_P(x),","); printf("]\n"); }
  printf("  p0: %p\n",ARRAY_P0(x));
  printf("  p1: %p\n",ARRAY_P1(x));
  printf("}\n");
  for(i=0; i<ARRAY_SIZE(x); i++){
    if(ARRAY_TYPE(x)=='a'){
      printf("array[%d]=",i);
      if(ARRAY_AVEC(x,i)==NULL){ printf("NULL\n"); }
      else{
        printf("array('%c',%d,[",ARRAY_TYPE(ARRAY_AVEC(x,i)),ARRAY_NDIM(ARRAY_AVEC(x,i)));
        libis_ivec_put(ARRAY_NDIM(ARRAY_AVEC(x,i)),ARRAY_DIM_P(ARRAY_AVEC(x,i)),",");
        printf("])\n");
      }
    }
    else if(ARRAY_TYPE(x)=='s'){ printf("array[%d]=%s\n",i,ARRAY_SVEC(x,i) ? ARRAY_SVEC(x,i) : "NULL"); }
    else if(ARRAY_TYPE(x)=='i'){ printf("array[%d]=%d\n",i,ARRAY_IVEC(x,i)); }
    else if(ARRAY_TYPE(x)=='d'){ printf("array[%d]=%.7g\n",i,ARRAY_DVEC(x,i)); }
    else if(ARRAY_TYPE(x)=='z'){ printf("array[%d]=(%.7g, %.7g)\n",i,Z_R(ARRAY_ZVEC(x,i)),Z_I(ARRAY_ZVEC(x,i))); }
    else if(ARRAY_TYPE(x)=='r'){ mpfr_printf("array[%d]=%.7Rg\n",i,ARRAY_RVEC(x,i)); }
    else if(ARRAY_TYPE(x)=='c'){ mpfr_printf("array[%d]=(%.7Rg, %.7Rg)\n",i,C_R(ARRAY_CVEC(x,i)),C_I(ARRAY_CVEC(x,i))); }
    else if(ARRAY_TYPE(x)=='R'){ mpfr_printf("array[%d]=[%.7Rg, %.7Rg]\n",i,ARRAY_RVEC0(x,i),ARRAY_RVEC1(x,i)); }
    else if(ARRAY_TYPE(x)=='C'){ mpfr_printf("array[%d]=[(%.7Rg, %.7Rg), (%.7Rg, %.7Rg)]\n",i,C_R(ARRAY_CVEC0(x,i)),C_I(ARRAY_CVEC0(x,i)),C_R(ARRAY_CVEC1(x,i)),C_I(ARRAY_CVEC1(x,i))); }
  }
}


/**
 @if en
 @brief Print a named array with the specified format.
 @param[in] x Borrowed input array x.
 @param[in] name Label.
 @param[in] format f, e or g. Other values select g.
 @param[in] digits Digit count. Negative values select six.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 libis_array_print(x, name, format, digits);
 @endcode
 @see libis_array_is_empty(), libis_ivec_allocate(), libis_array_get_index(), libis_ivec_put(), libis_svec_print()
 @else
 @brief 名前と書式を指定して配列を表示。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] name 表示名。
 @param[in] format f、e、g のいずれか。それ以外は g。
 @param[in] digits 桁数。負の場合は 6。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 libis_array_print(x, name, format, digits);
 @endcode
 @see libis_array_is_empty(), libis_ivec_allocate(), libis_array_get_index(), libis_ivec_put(), libis_svec_print()
 @endif
 */
void libis_array_print(array *x, char *name, char format, int digits)
{
  int i,k,*I=NULL;
  if(libis_array_is_empty(x)){
    if(name!=NULL){ printf("%s=NULL\n",name); }else{ printf("NULL\n"); }
    return;
  }
  if(!(format=='f' || format=='e' || format=='g')){ format='g'; }
  if(digits<0){ digits=6; }
  if(ARRAY_TYPE(x)=='a'){
    I=libis_ivec_allocate(ARRAY_NDIM(x));
    for(k=0; k<ARRAY_SIZE(x); k++){
      libis_array_get_index(I,x,k);
      if(name!=NULL){ printf("%s",name); }
      for(i=0; i<ARRAY_NDIM(x); i++){ printf("[%d]",I[i]); }
      if(ARRAY_AVEC(x,k)==NULL){
        printf("=NULL\n");
      }else{
        printf("=array('%c',%d,[",ARRAY_TYPE(ARRAY_AVEC(x,k)),ARRAY_NDIM(ARRAY_AVEC(x,k)));
        libis_ivec_put(ARRAY_NDIM(ARRAY_AVEC(x,k)),ARRAY_DIM_P(ARRAY_AVEC(x,k)),",");
        printf("])\n");
      }
    }
    libis_ivec_free(I);
  }else{
    if(ARRAY_NDIM(x)==1){
      if(name!=NULL){ printf("%s=\n",name); }
      if(ARRAY_TYPE(x)=='s'){  libis_svec_print(ARRAY_SIZE(x),&ARRAY_SVEC(x,0),NULL); }
      if(ARRAY_TYPE(x)=='i'){  libis_ivec_print(ARRAY_SIZE(x),&ARRAY_IVEC(x,0),NULL); }
      if(ARRAY_TYPE(x)=='d'){  libis_dvec_print(ARRAY_SIZE(x),&ARRAY_DVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='z'){  libis_zvec_print(ARRAY_SIZE(x),&ARRAY_ZVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='r'){  libis_rvec_print(ARRAY_SIZE(x),&ARRAY_RVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='c'){  libis_cvec_print(ARRAY_SIZE(x),&ARRAY_CVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='R'){ libis_irvec_print(ARRAY_SIZE(x),&ARRAY_RVEC0(x,0),&ARRAY_RVEC1(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='C'){ libis_icvec_print(ARRAY_SIZE(x),&ARRAY_CVEC0(x,0),&ARRAY_CVEC1(x,0),NULL,format,digits); }
    }else{
      I=libis_ivec_allocate(ARRAY_NDIM(x));
      for(k=0; k<ARRAY_SIZE(x); k+=ARRAY_LD1(x)){
        libis_array_get_index(I,x,k);
        printf("%s%s",(name==NULL?"":name),(ARRAY_NDIM(x)==2?"":"[][]"));
        for(i=2; i<ARRAY_NDIM(x); i++){ printf("[%d]",I[i]); }
        printf("=\n");
        if(ARRAY_TYPE(x)=='s'){  libis_smat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_S(x)+k,ARRAY_LD0(x),NULL); }
        if(ARRAY_TYPE(x)=='i'){  libis_imat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_I(x)+k,ARRAY_LD0(x),NULL); }
        if(ARRAY_TYPE(x)=='d'){  libis_dmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_D(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='z'){  libis_zmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_Z(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='r'){  libis_rmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='c'){  libis_cmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='R'){ libis_irmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x)+k,ARRAY_LD0(x),ARRAY_P1_R(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='C'){ libis_icmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x)+k,ARRAY_LD0(x),ARRAY_P1_C(x)+k,ARRAY_LD0(x),NULL,format,digits); }
      }
      I=libis_ivec_free(I);
    }
  }
}


/** @} */

///////////////////////////////////////////////

/** @name array型の要素に関する関数 */
/** @{ */

/**
 @if en
 @brief Expand a linear offset into zero-based subscripts.
 @param[out] index One integer per axis.
 @param[in] x Borrowed input array x.
 @param[in] t Valid linear offset.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value. Null arguments, empty arrays and invalid offsets trigger LIBIS_FAIL.
 @code{.c}
 libis_array_get_index(index, x, t);
 @endcode
 @see array.c
 @else
 @brief 一次元の位置を 0 始まりの多次元添字に変換。
 @param[out] index 各軸に整数一つ。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] t 範囲内の一次元添字。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。 NULL、空配列、範囲外の位置では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_array_get_index(index, x, t);
 @endcode
 @see array.c
 @endif
 */
void libis_array_get_index(int *index, array *x, int t)
{
  int i;
  NULL_EXC2(index,x);
  if(libis_array_is_empty(x) || t<0 || t>=ARRAY_SIZE(x)) LIBIS_FAIL();
  if(ARRAY_NDIM(x)==1){ index[0]=t; }
  else{
    for(i=ARRAY_NDIM(x)-1; i>=1; i--){
      index[i]=t/ARRAY_LD(x,i-1);
      index[i-1]=t%ARRAY_LD(x,i-1);
      t=index[i-1];
    }
  }
}

/**
 @if en
 @brief Compute index[0] plus the sum of index[i] times LD[i−1] for i ≥ 1.
 @param[in] index Valid zero-based subscripts.
 @param[in] x Borrowed input array x.
 @return Linear position or −1 for a null argument, empty array or invalid subscript.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = libis_array_get_position(index, x);
 @endcode
 @see array.c
 @else
 @brief index[0] に i ≥ 1 の index[i] と LD[i−1] の積の総和を加算。
 @param[in] index 有効な 0 始まりの添字。
 @param[in] x 呼出側所有の入力配列 x。
 @return 一次元添字。引数が NULL、空配列、添字が範囲外の場合は −1。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = libis_array_get_position(index, x);
 @endcode
 @see array.c
 @endif
 */
int libis_array_get_position(int *index, array *x)
{
  int i,k=0;
  if(!index || libis_array_is_empty(x)) return -1;
  for(i=0; i<ARRAY_NDIM(x); i++){
    if(index[i]<0 || index[i]>=ARRAY_DIM(x,i)) return -1;
    k+=index[i]*(i ? ARRAY_LD(x,i-1) : 1);
  }
  return k;
}

/** @} */

///////////////////////////////////////////////

/** @name array型のキャストに関する関数 */
/** @{ */

/**
 @if en
 @brief Convert between d, z, r, c, R and C. Other type pairs return NULL.
 @param[in] type Array type code.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get(type, x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_dvec(), libis_dvec_set_zvec(), libis_dvec_set_rvec(), libis_dvec_set_cvec()
 @else
 @brief d、z、r、c、R、C の相互変換。対象外の型の組は NULL を返す。
 @param[in] type 配列の型記号。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get(type, x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_dvec(), libis_dvec_set_zvec(), libis_dvec_set_rvec(), libis_dvec_set_cvec()
 @endif
 */
array *libis_array_get(int type, array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(type=='d'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='z'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='r'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='c'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='R'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_idvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_izvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='C'){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_idvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_izvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  return y;
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] x Borrowed input array x.
 @param[in] format Single character f, e or g. Other values select g.
 @param[in] digits Digit count. Negative values select six.
 @return New array, or NULL for a null input or an array of arrays. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_char(x, format, digits);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_get_svec(), libis_dvec_get_svec(), libis_zvec_get_svec()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] format f、e、g のいずれか 1 文字。それ以外は g。
 @param[in] digits 桁数。負の場合は 6。
 @return 新規配列。入力が NULL または配列の配列なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_char(x, format, digits);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_get_svec(), libis_dvec_get_svec(), libis_zvec_get_svec()
 @endif
 */
array *libis_array_get_char(array *x, char format, int digits)
{
  array *y=NULL;
  if(!(format=='f' || format=='e' || format=='g')){ format='g'; }
  if(digits<0){ digits=6; }
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_svec_copy (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_ivec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_D(x),format,digits); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_Z(x),format,digits); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_R(x),format,digits); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_C(x),format,digits); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_R(x),ARRAY_P1_R(x),format,digits); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_C(x),ARRAY_P1_C(x),format,digits); }
  return y;
}

/**
 @if en
 @brief Convert entries to integers.
 @param[in] x Borrowed input array x.
 @return New array, or NULL for a null input or an array of arrays. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_int(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_svec(), libis_ivec_copy(), libis_dvec_get_ivec(), libis_zvec_get_ivec()
 @else
 @brief 各要素を整数に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。入力が NULL または配列の配列なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_int(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_svec(), libis_ivec_copy(), libis_dvec_get_ivec(), libis_zvec_get_ivec()
 @endif
 */
array *libis_array_get_int(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_ivec_set_svec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_ivec_copy  (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to real form. Copy integer and string arrays unchanged.
 @param[in] x Borrowed input array x.
 @return New array, or NULL for a null input or an array of arrays. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_real(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_dvec_real_zvec()
 @else
 @brief 実数形式に変換。整数・文字列配列は同じ型で複製。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。入力が NULL または配列の配列なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_real(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_dvec_copy_dvec(), libis_dvec_real_zvec()
 @endif
 */
array *libis_array_get_real(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_svec_copy(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_ivec_copy(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_real_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_real_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_real_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to complex form. Copy integer and string arrays unchanged.
 @param[in] x Borrowed input array x.
 @return New array, or NULL for a null input or an array of arrays. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_complex(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_zvec_set_dvec(), libis_zvec_copy_zvec()
 @else
 @brief 複素数形式に変換。整数・文字列配列は同じ型で複製。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。入力が NULL または配列の配列なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_complex(x);
 @endcode
 @see libis_array_allocate(), libis_svec_copy(), libis_ivec_copy(), libis_zvec_set_dvec(), libis_zvec_copy_zvec()
 @endif
 */
array *libis_array_get_complex(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=libis_array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_svec_copy  (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_ivec_copy  (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_copy_cvec  (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_copy_icvec  (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

static int array_has_imaginary_unit(array *x)
{
  int i;
  for(i=0;i<ARRAY_SIZE(x);i++){
    const char *s=ARRAY_SVEC(x,i);
    if(!s) continue;
    for(;*s;s++){
      if((*s=='i' || *s=='I' || *s=='j' || *s=='J') &&
         (!s[1] || strchr(", ]()\t\n",s[1]))) return 1;
    }
  }
  return 0;
}

/**
 @if en
 @brief Convert to double or double complex.
 @param[in] x Borrowed input array x.
 @return New array, or NULL for a null input or an array of arrays. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_double(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_svec(), libis_zvec_set_svec(), libis_dvec_set_ivec()
 @else
 @brief 倍精度の実数または複素数に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。入力が NULL または配列の配列なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_double(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_svec(), libis_zvec_set_svec(), libis_dvec_set_ivec()
 @endif
 */
array *libis_array_get_double(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=array_has_imaginary_unit(x); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_set_ivec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_get_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_get_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_get_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_get_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to multiprecision point values.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_multi(x);
 @endcode
 @see libis_array_allocate(), libis_cvec_set_svec(), libis_rvec_set_svec(), libis_rvec_set_ivec()
 @else
 @brief 多倍長の点数値に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_multi(x);
 @endcode
 @see libis_array_allocate(), libis_cvec_set_svec(), libis_rvec_set_svec(), libis_rvec_set_ivec()
 @endif
 */
array *libis_array_get_multi(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=array_has_imaginary_unit(x); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_ivec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to multiprecision intervals.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_imulti(x);
 @endcode
 @see libis_array_allocate(), libis_icvec_set_svec(), libis_irvec_set_svec(), libis_irvec_set_ivec_ivec()
 @else
 @brief 多倍長区間に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_imulti(x);
 @endcode
 @see libis_array_allocate(), libis_icvec_set_svec(), libis_irvec_set_svec(), libis_irvec_set_ivec_ivec()
 @endif
 */
array *libis_array_get_imulti(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=array_has_imaginary_unit(x); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_ivec_ivec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_I(x),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_idvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_izvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_irvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_icvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_irvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_set_icvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Construct intervals from matching lower and upper arrays.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Both inputs must be double precision (d or z) or both multiprecision (r or c). A shape or type mismatch returns NULL.
 @code{.c}
 array * result = libis_array_interval_from_bounds(x0, x1);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_irvec_set_idvec(), libis_icvec_set_dvec_zvec(), libis_icvec_set_zvec_dvec()
 @else
 @brief 同じ形状の下端と上端から区間を構成。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 両入力はともに倍精度（d または z）またはともに多倍長（r または c）とする。形状や型が条件を満たさないと NULL を返す。
 @code{.c}
 array * result = libis_array_interval_from_bounds(x0, x1);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_irvec_set_idvec(), libis_icvec_set_dvec_zvec(), libis_icvec_set_zvec_dvec()
 @endif
 */
array *libis_array_interval_from_bounds(array *x0, array *x1)
{
  array *y=NULL;
  if(x0==NULL || x1==NULL){ return y; }
  if(!libis_array_same_dim_check(x0,x1)){ return y; }
  if(ARRAY_TYPE(x0)=='d' && ARRAY_TYPE(x1)=='d'){ y=libis_array_allocate('R',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_irvec_set_idvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x0),ARRAY_P0_D(x1)); }
  if(ARRAY_TYPE(x0)=='d' && ARRAY_TYPE(x1)=='z'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_dvec_zvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x0),ARRAY_P0_Z(x1)); }
  if(ARRAY_TYPE(x0)=='z' && ARRAY_TYPE(x1)=='d'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_zvec_dvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x0),ARRAY_P0_D(x1)); }
  if(ARRAY_TYPE(x0)=='z' && ARRAY_TYPE(x1)=='z'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_izvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x0),ARRAY_P0_Z(x1)); }
  if(ARRAY_TYPE(x0)=='r' && ARRAY_TYPE(x1)=='r'){ y=libis_array_allocate('R',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_irvec_set_irvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x0),ARRAY_P0_R(x1)); }
  if(ARRAY_TYPE(x0)=='r' && ARRAY_TYPE(x1)=='c'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_rvec_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x0),ARRAY_P0_C(x1)); }
  if(ARRAY_TYPE(x0)=='c' && ARRAY_TYPE(x1)=='r'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_cvec_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x0),ARRAY_P0_R(x1)); }
  if(ARRAY_TYPE(x0)=='c' && ARRAY_TYPE(x1)=='c'){ y=libis_array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); libis_icvec_set_icvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x0),ARRAY_P0_C(x1)); }
  return y;
}

/**
 @if en
 @brief Combine matching real and imaginary arrays.
 @param[in] xr Real components.
 @param[in] xi Imaginary components.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Both inputs must have the same type d, r or R. A shape or type mismatch returns NULL.
 @code{.c}
 array * result = libis_array_complex_from_parts(xr, xi);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_zvec_set_dvec_dvec(), libis_cvec_set_rvec_rvec(), libis_icvec_set_irvec_irvec()
 @else
 @brief 同じ形状の実部と虚部を合成。
 @param[in] xr 実部。
 @param[in] xi 虚部。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 両入力は同じ型 d、r または R とする。形状や型が条件を満たさないと NULL を返す。
 @code{.c}
 array * result = libis_array_complex_from_parts(xr, xi);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_zvec_set_dvec_dvec(), libis_cvec_set_rvec_rvec(), libis_icvec_set_irvec_irvec()
 @endif
 */
array *libis_array_complex_from_parts(array *xr, array *xi)
{
  array *y=NULL;
  if(xr==NULL || xi==NULL){ return y; }
  if(!libis_array_same_dim_check(xr,xi)){ return y; }
  if(ARRAY_TYPE(xr)=='d' && ARRAY_TYPE(xi)=='d'){ y=libis_array_allocate('z',ARRAY_NDIM(xr),ARRAY_DIM_P(xr));  libis_zvec_set_dvec_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(xr),ARRAY_P0_D(xi)); }
  if(ARRAY_TYPE(xr)=='r' && ARRAY_TYPE(xi)=='r'){ y=libis_array_allocate('c',ARRAY_NDIM(xr),ARRAY_DIM_P(xr));  libis_cvec_set_rvec_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(xr),ARRAY_P0_R(xi)); }
  if(ARRAY_TYPE(xr)=='R' && ARRAY_TYPE(xi)=='R'){ y=libis_array_allocate('C',ARRAY_NDIM(xr),ARRAY_DIM_P(xr)); libis_icvec_set_irvec_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(xr),ARRAY_P0_R(xi),ARRAY_P1_R(xr),ARRAY_P1_R(xi)); }
  return y;
}

/** @} */

///////////////////////////////////////////////

/** @name array型の１入力演算に関する関数 */
/** @{ */


/**
 @if en
 @brief Collect element precisions in bits.
 @param[in] x Borrowed input array x.
 @return New integer array, zero-filled for types a, s and i. NULL for a null input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_prec(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_ivec_set_all(), libis_rvec_get_prec(), libis_cvec_get_prec()
 @else
 @brief 各要素の精度をビット単位で取得。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規整数配列。型 a、s、i では零で埋める。入力が NULL なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_prec(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_ivec_set_all(), libis_rvec_get_prec(), libis_cvec_get_prec()
 @endif
 */
array *libis_array_get_prec(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  libis_ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='d'){ libis_ivec_set_all  (ARRAY_SIZE(y),ARRAY_P0_I(y),53); }
  if(ARRAY_TYPE(x)=='z'){ libis_ivec_set_all  (ARRAY_SIZE(y),ARRAY_P0_I(y),53); }
  if(ARRAY_TYPE(x)=='r'){ libis_rvec_get_prec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_cvec_get_prec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_irvec_get_prec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_icvec_get_prec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Return signs for numeric arrays using the real component and interval midpoint where applicable. String arrays yield zeros.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_get_sign(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_rvec_get_sgn(), libis_cvec_get_real_sgn(), libis_irvec_get_mid_sgn()
 @else
 @brief 数値配列の符号を返す。複素数は実部、区間は中点を使う。文字列配列は零。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_get_sign(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_rvec_get_sgn(), libis_cvec_get_real_sgn(), libis_irvec_get_mid_sgn()
 @endif
 */
array *libis_array_get_sign(array *x)
{
  int i;
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  libis_ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='d'){ libis_dvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='i' || ARRAY_TYPE(x)=='z'){
    for(i=0;i<ARRAY_SIZE(x);i++){
      double v=ARRAY_TYPE(x)=='i' ? ARRAY_IVEC(x,i) : Z_R(ARRAY_ZVEC(x,i));
      ARRAY_IVEC(y,i)=(v>0)-(v<0);
    }
  }
  if(ARRAY_TYPE(x)=='r'){ libis_rvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_cvec_get_real_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_irvec_get_mid_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_icvec_get_mid_real_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Collect exponents through the type-specific routine.
 @param[in] x Borrowed input array x.
 @return New integer array, zero-filled for types a, s and i. NULL for a null input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note For real intervals, libis_irget_mid_exp uses the binary exponent of the midpoint.
 @code{.c}
 array * result = libis_array_get_exp(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_dvec_get_exp(), libis_zvec_get_exp(), libis_rvec_get_exp()
 @else
 @brief 型別の関数で各要素の指数を取得。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規整数配列。型 a、s、i では零で埋める。入力が NULL なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 実区間では libis_irget_mid_exp が中点の二進指数を返す。
 @code{.c}
 array * result = libis_array_get_exp(x);
 @endcode
 @see libis_array_allocate(), libis_ivec_set_zeros(), libis_dvec_get_exp(), libis_zvec_get_exp(), libis_rvec_get_exp()
 @endif
 */
array *libis_array_get_exp(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  libis_ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='d'){ libis_dvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ libis_zvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ libis_rvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_cvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_irvec_get_mid_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_icvec_get_mid_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build a NaN mask.
 @param[in] x Borrowed input array x.
 @return New integer array, zero-filled for types a, s and i. NULL for a null input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_isnan(x);
 @endcode
 @see libis_array_allocate(), libis_isnan_dvec(), libis_isnan_zvec(), libis_isnan_rvec(), libis_isnan_cvec()
 @else
 @brief NaN の判定配列を作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規整数配列。型 a、s、i では零で埋める。入力が NULL なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_isnan(x);
 @endcode
 @see libis_array_allocate(), libis_isnan_dvec(), libis_isnan_zvec(), libis_isnan_rvec(), libis_isnan_cvec()
 @endif
 */
array *libis_array_isnan(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='d'){ libis_isnan_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ libis_isnan_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ libis_isnan_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_isnan_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_isnan_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_isnan_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build an infinity mask.
 @param[in] x Borrowed input array x.
 @return New integer array, zero-filled for types a, s and i. NULL for a null input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_isinf(x);
 @endcode
 @see libis_array_allocate(), libis_isinf_dvec(), libis_isinf_zvec(), libis_isinf_rvec(), libis_isinf_cvec()
 @else
 @brief 無限大の判定配列を作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規整数配列。型 a、s、i では零で埋める。入力が NULL なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_isinf(x);
 @endcode
 @see libis_array_allocate(), libis_isinf_dvec(), libis_isinf_zvec(), libis_isinf_rvec(), libis_isinf_cvec()
 @endif
 */
array *libis_array_isinf(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='d'){ libis_isinf_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ libis_isinf_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ libis_isinf_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_isinf_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_isinf_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_isinf_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build a finiteness mask. All integers are finite. Strings and nested arrays yield zeros.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_isfinite(x);
 @endcode
 @see libis_array_allocate(), libis_isfinite_dvec(), libis_isfinite_zvec(), libis_isfinite_rvec(), libis_isfinite_cvec()
 @else
 @brief 有限値の判定配列を作成。整数はすべて有限。文字列と入れ子配列では零。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_isfinite(x);
 @endcode
 @see libis_array_allocate(), libis_isfinite_dvec(), libis_isfinite_zvec(), libis_isfinite_rvec(), libis_isfinite_cvec()
 @endif
 */
array *libis_array_isfinite(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='i'){ libis_ivec_set_ones(ARRAY_SIZE(y),ARRAY_P0_I(y)); }
  if(ARRAY_TYPE(x)=='d'){ libis_isfinite_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ libis_isfinite_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ libis_isfinite_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ libis_isfinite_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ libis_isfinite_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ libis_isfinite_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `-x`.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_neg(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_neg_dvec(), libis_zvec_neg_zvec(), libis_rvec_neg_rvec(), libis_cvec_neg_cvec()
 @else
 @brief 要素別の `-x`。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_neg(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_neg_dvec(), libis_zvec_neg_zvec(), libis_rvec_neg_rvec(), libis_cvec_neg_cvec()
 @endif
 */
array *libis_array_neg(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_neg_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),             ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_neg_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),             ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_neg_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),             ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_neg_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),             ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_neg_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_neg_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `floor(x)`.
 @param[in] x Borrowed array of type d, z, r, c, R, C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_floor(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intfloor_dvec(), libis_zvec_intfloor_zvec(), libis_rvec_intfloor_rvec(), libis_cvec_intfloor_cvec()
 @else
 @brief 要素別の `floor(x)`。
 @param[in] x 型が d, z, r, c, R, C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_floor(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intfloor_dvec(), libis_zvec_intfloor_zvec(), libis_rvec_intfloor_rvec(), libis_cvec_intfloor_cvec()
 @endif
 */
array *libis_array_floor(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_intfloor_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_intfloor_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_intfloor_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_intfloor_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_intfloor_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_intfloor_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `ceil(x)`.
 @param[in] x Borrowed array of type d, z, r, c, R, C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_ceil(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intceil_dvec(), libis_zvec_intceil_zvec(), libis_rvec_intceil_rvec(), libis_cvec_intceil_cvec()
 @else
 @brief 要素別の `ceil(x)`。
 @param[in] x 型が d, z, r, c, R, C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_ceil(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intceil_dvec(), libis_zvec_intceil_zvec(), libis_rvec_intceil_rvec(), libis_cvec_intceil_cvec()
 @endif
 */
array *libis_array_ceil(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_intceil_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_intceil_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_intceil_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_intceil_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_intceil_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_intceil_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `round(x)`.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_round(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intround_dvec(), libis_zvec_intround_zvec(), libis_rvec_intround_rvec(), libis_cvec_intround_cvec()
 @else
 @brief 要素別の `round(x)`。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_round(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_intround_dvec(), libis_zvec_intround_zvec(), libis_rvec_intround_rvec(), libis_cvec_intround_cvec()
 @endif
 */
array *libis_array_round(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_intround_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_intround_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_intround_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_intround_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_intround_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_intround_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `trunc(x)`.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_trunc(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_inttrunc_dvec(), libis_zvec_inttrunc_zvec(), libis_rvec_inttrunc_rvec(), libis_cvec_inttrunc_cvec()
 @else
 @brief 要素別の `trunc(x)`。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_trunc(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_inttrunc_dvec(), libis_zvec_inttrunc_zvec(), libis_rvec_inttrunc_rvec(), libis_cvec_inttrunc_cvec()
 @endif
 */
array *libis_array_trunc(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_inttrunc_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_inttrunc_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_inttrunc_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_inttrunc_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_inttrunc_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_inttrunc_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `trunc2(x,y)`. Pass valid arrays. Use r,c,R,C for x and a type-d scalar or matching array of digit counts for y.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_trunc2(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate(), libis_rvec_trunc2_rvec(), libis_cvec_trunc2_cvec(), libis_irvec_trunc2_irvec()
 @else
 @brief 要素別の `trunc2(x,y)`。 x は r,c,R,C。y は型 d のスカラーまたは x と同形の桁数配列。両引数は有効な配列を渡す。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_trunc2(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate(), libis_rvec_trunc2_rvec(), libis_cvec_trunc2_cvec(), libis_irvec_trunc2_irvec()
 @endif
 */
array *libis_array_trunc2(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL) return NULL;
  if(ARRAY_TYPE(y)=='d' && libis_array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_trunc2_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_trunc2_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_trunc2_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_trunc2_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
  }else if(ARRAY_TYPE(y)=='d' && libis_array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_trunc2_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_trunc2_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_trunc2_irvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_trunc2_icvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)); }
    }
  return z;
}

/**
 @if en
 @brief Elementwise `trunc10(x,y)`. Pass valid arrays. Use r,c,R,C for x and a type-d scalar or matching array of digit counts for y.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_trunc10(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate(), libis_rvec_trunc10_rvec(), libis_cvec_trunc10_cvec(), libis_irvec_trunc10_irvec()
 @else
 @brief 要素別の `trunc10(x,y)`。 x は r,c,R,C。y は型 d のスカラーまたは x と同形の桁数配列。両引数は有効な配列を渡す。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_trunc10(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate(), libis_rvec_trunc10_rvec(), libis_cvec_trunc10_cvec(), libis_irvec_trunc10_irvec()
 @endif
 */
array *libis_array_trunc10(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(ARRAY_TYPE(y)=='d' && libis_array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_trunc10_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_trunc10_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_trunc10_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_trunc10_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),libis_int_from_double(ARRAY_P0_D(y)[0])); }
  }else if(ARRAY_TYPE(y)=='d' && libis_array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_trunc10_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_trunc10_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_trunc10_irvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_trunc10_icvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)); }
  }
  return z;
}

/**
 @if en
 @brief Extract the lower bound for R,C. Copy r,c. Return NULL for d,z.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Multiprecision results preserve the source precision of each selected endpoint.
 @code{.c}
 array * result = libis_array_imulti_lower(x);
 @endcode
 @see libis_array_allocate(), libis_rvec_clone_rvec(), libis_cvec_clone_cvec()
 @else
 @brief R,C は下端、r,c は入力の複製。d,z は NULL。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 多倍長の結果は抽出した各端点の元の精度を保つ。
 @code{.c}
 array * result = libis_array_imulti_lower(x);
 @endcode
 @see libis_array_allocate(), libis_rvec_clone_rvec(), libis_cvec_clone_cvec()
 @endif
 */
array *libis_array_imulti_lower(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  return y;
}

/**
 @if en
 @brief Extract the upper bound for R,C. Copy d,z,r,c.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Multiprecision results preserve the source precision of each selected endpoint.
 @code{.c}
 array * result = libis_array_imulti_upper(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec(), libis_rvec_clone_rvec(), libis_cvec_clone_cvec()
 @else
 @brief R,C は上端、d,z,r,c は入力の複製。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 多倍長の結果は抽出した各端点の元の精度を保つ。
 @code{.c}
 array * result = libis_array_imulti_upper(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec(), libis_rvec_clone_rvec(), libis_cvec_clone_cvec()
 @endif
 */
array *libis_array_imulti_upper(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Compute interval radii.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_imulti_rad(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_zeros(), libis_zvec_set_zeros(), libis_rvec_set_zeros(), libis_cvec_set_zeros()
 @else
 @brief 区間の半径を計算。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_imulti_rad(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_zeros(), libis_zvec_set_zeros(), libis_rvec_set_zeros(), libis_cvec_set_zeros()
 @endif
 */
array *libis_array_imulti_rad(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_D(y)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_Z(y)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_C(y)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_rad_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_rad_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Compute interval midpoints.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_imulti_mid(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec(), libis_rvec_copy_rvec(), libis_cvec_copy_cvec()
 @else
 @brief 区間の中点を計算。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_imulti_mid(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_copy_zvec(), libis_rvec_copy_rvec(), libis_cvec_copy_cvec()
 @endif
 */
array *libis_array_imulti_mid(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_mid_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_mid_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Upper bound on the magnitude.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_imulti_mag(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @else
 @brief 絶対値の上限。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_imulti_mag(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @endif
 */
array *libis_array_imulti_mag(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_mag_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_mag_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Lower bound on the magnitude.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_imulti_mig(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @else
 @brief 絶対値の下限。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_imulti_mig(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @endif
 */
array *libis_array_imulti_mig(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_mig_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_mig_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Extract real parts, copying integer and string arrays unchanged.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_real(x);
 @endcode
 @see libis_array_get_real()
 @else
 @brief 実部を取り出す。整数と文字列の配列はそのまま複製する。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_real(x);
 @endcode
 @see libis_array_get_real()
 @endif
 */
array *libis_array_real(array *x)
{
  return libis_array_get_real(x);
}

/**
 @if en
 @brief Extract the imaginary part.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_imag(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_zeros(), libis_dvec_imag_zvec(), libis_rvec_set_zeros(), libis_rvec_imag_cvec()
 @else
 @brief 虚部を抽出。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_imag(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_set_zeros(), libis_dvec_imag_zvec(), libis_rvec_set_zeros(), libis_rvec_imag_cvec()
 @endif
 */
array *libis_array_imag(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_D(y)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_imag_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_imag_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_imag_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `conj(x)`.
 @param[in] x Borrowed array of type d, z, r, c, R, C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_conj(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_conj_zvec(), libis_rvec_copy_rvec(), libis_cvec_conj_cvec()
 @else
 @brief 要素別の `conj(x)`。
 @param[in] x 型が d, z, r, c, R, C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_conj(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_copy_dvec(), libis_zvec_conj_zvec(), libis_rvec_copy_rvec(), libis_cvec_conj_cvec()
 @endif
 */
array *libis_array_conj(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_conj_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),              ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_conj_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),              ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_conj_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `|x|`.
 @param[in] x Borrowed array of type d, z, r, c, R, C.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_abs(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @else
 @brief 要素別の `|x|`。
 @param[in] x 型が d, z, r, c, R, C の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_abs(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_abs_dvec(), libis_dvec_abs_zvec(), libis_rvec_abs_rvec(), libis_rvec_abs_cvec()
 @endif
 */
array *libis_array_abs(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_abs_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_abs_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Reduce the array to its maximum.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return Owned scalar or NULL for empty, null or unsupported input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_max(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dmax_dvec(), libis_zmax_zvec(), libis_rmax_rvec(), libis_cmax_cvec()
 @else
 @brief 全要素の最大値を計算。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 空配列、NULL、未対応型の場合は NULL。結果のスカラーは libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_max(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dmax_dvec(), libis_zmax_zvec(), libis_rmax_rvec(), libis_cmax_cvec()
 @endif
 */
array *libis_array_max(array *x)
{
  array *y=NULL;
  if(libis_array_is_empty(x)){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=libis_dmax_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=libis_zmax_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate_scalar('r'); libis_rmax_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate_scalar('c'); libis_cmax_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate_scalar('R'); libis_irmax_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate_scalar('C'); libis_icmax_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Reduce the array to its minimum.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return Owned scalar or NULL for empty, null or unsupported input. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_min(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dmin_dvec(), libis_zmin_zvec(), libis_rmin_rvec(), libis_cmin_cvec()
 @else
 @brief 全要素の最小値を計算。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 空配列、NULL、未対応型の場合は NULL。結果のスカラーは libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_min(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dmin_dvec(), libis_zmin_zvec(), libis_rmin_rvec(), libis_cmin_cvec()
 @endif
 */
array *libis_array_min(array *x)
{
  array *y=NULL;
  if(libis_array_is_empty(x)){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=libis_dmin_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=libis_zmin_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate_scalar('r'); libis_rmin_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate_scalar('c'); libis_cmin_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate_scalar('R'); libis_irmin_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate_scalar('C'); libis_icmin_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Sum all entries into a scalar.
 @param[in] x Borrowed array of type d, z, r, c, R or C.
 @return Owned scalar, zero for an empty array. A null input or unsupported type returns NULL. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_sum(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dsum_dvec(), libis_zsum_zvec(), libis_rsum_rvec(), libis_csum_cvec()
 @else
 @brief 全要素を合計してスカラーを作成。
 @param[in] x 型が d、z、r、c、R または C の入力配列。
 @return 結果のスカラー。空配列なら零。入力が NULL または未対応型なら NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_sum(x);
 @endcode
 @see libis_array_allocate_scalar(), libis_dsum_dvec(), libis_zsum_zvec(), libis_rsum_rvec(), libis_csum_cvec()
 @endif
 */
array *libis_array_sum(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=libis_dsum_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=libis_zsum_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate_scalar('r'); libis_rsum_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate_scalar('c'); libis_csum_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate_scalar('R'); libis_irsum_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate_scalar('C'); libis_icsum_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `max2(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Use matching types r, c, R or C. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_max2(x, y);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_rvec_max2_rvec_rvec(), libis_cvec_max2_cvec_cvec(), libis_irvec_max2_irvec_irvec()
 @else
 @brief 要素別の `max2(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 型は r, c, R, C の同一型。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_max2(x, y);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_rvec_max2_rvec_rvec(), libis_cvec_max2_cvec_cvec(), libis_irvec_max2_irvec_irvec()
 @endif
 */
array *libis_array_max2(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(ARRAY_TYPE(x)!=ARRAY_TYPE(y)) return NULL;
  if(libis_array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_max2_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_max2_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_max2_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_max2_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }else if(libis_array_is_scalar(x)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_rvec_max2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_cvec_max2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_irvec_max2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_icvec_max2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }else if(libis_array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_max2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_max2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_max2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_max2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `min2(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Use matching types r, c, R or C. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_min2(x, y);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_rvec_min2_rvec_rvec(), libis_cvec_min2_cvec_cvec(), libis_irvec_min2_irvec_irvec()
 @else
 @brief 要素別の `min2(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 型は r, c, R, C の同一型。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_min2(x, y);
 @endcode
 @see libis_array_same_dim_check(), libis_array_allocate(), libis_rvec_min2_rvec_rvec(), libis_cvec_min2_cvec_cvec(), libis_irvec_min2_irvec_irvec()
 @endif
 */
array *libis_array_min2(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(ARRAY_TYPE(x)!=ARRAY_TYPE(y)) return NULL;
  if(libis_array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_min2_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_min2_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_min2_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_min2_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }else if(libis_array_is_scalar(x)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_rvec_min2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_cvec_min2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_irvec_min2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_icvec_min2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }else if(libis_array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_min2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_min2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_irvec_min2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=libis_array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_icvec_min2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `exp(x)`.
 @param[in] x Borrowed array of type d, z, r, c.
 @return NULL for a null input or unsupported type. Release the new array with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_exp(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_exp_dvec(), libis_zvec_exp_zvec(), libis_rvec_exp_rvec(), libis_cvec_exp_cvec()
 @else
 @brief 要素別の `exp(x)`。
 @param[in] x 型が d, z, r, c の入力配列。
 @return 入力が NULL または未対応型なら NULL。新規配列は libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_exp(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_exp_dvec(), libis_zvec_exp_zvec(), libis_rvec_exp_rvec(), libis_cvec_exp_cvec()
 @endif
 */
array *libis_array_exp(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_dvec_exp_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_zvec_exp_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_rvec_exp_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  libis_cvec_exp_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `sqrt(x)`.
 @param[in] x Borrowed array of type d, z, r or c.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details If any finite real input produces NaN, the entire array is recomputed in complex arithmetic. Unsupported types give NULL.
 @code{.c}
 array * result = libis_array_sqrt(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_sqrt_dvec(), libis_zvec_sqrt_zvec(), libis_rvec_sqrt_rvec(), libis_cvec_sqrt_cvec()
 @else
 @brief 要素別の `sqrt(x)`。
 @param[in] x 型が d、z、r または c の入力配列。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 有限の実数入力に対する結果に NaN があれば配列全体を複素数で再計算する。未対応型では NULL を返す。
 @code{.c}
 array * result = libis_array_sqrt(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_sqrt_dvec(), libis_zvec_sqrt_zvec(), libis_rvec_sqrt_rvec(), libis_cvec_sqrt_cvec()
 @endif
 */
array *libis_array_sqrt(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_sqrt_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x));  }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_sqrt_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x));  }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_sqrt_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x));  }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_sqrt_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x));  }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(y)=='d' && libis_dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=libis_array_free(y); y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_sqrt_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(y)=='r' && libis_rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=libis_array_free(y); y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_sqrt_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log(x)`.
 @param[in] x Borrowed array of type d, z, r or c.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details If any finite real input produces NaN, the entire array is recomputed in complex arithmetic. Unsupported types give NULL.
 @code{.c}
 array * result = libis_array_log(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log_dvec(), libis_zvec_log_zvec(), libis_rvec_log_rvec(), libis_cvec_log_cvec()
 @else
 @brief 要素別の `log(x)`。
 @param[in] x 型が d、z、r または c の入力配列。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 有限の実数入力に対する結果に NaN があれば配列全体を複素数で再計算する。未対応型では NULL を返す。
 @code{.c}
 array * result = libis_array_log(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log_dvec(), libis_zvec_log_zvec(), libis_rvec_log_rvec(), libis_cvec_log_cvec()
 @endif
 */
array *libis_array_log(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_log_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_log_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && libis_dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=libis_array_free(y); y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && libis_rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=libis_array_free(y); y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log2(x)`.
 @param[in] x Borrowed array of type d, z, r or c.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details If any finite real input produces NaN, the entire array is recomputed in complex arithmetic. Unsupported types give NULL.
 @code{.c}
 array * result = libis_array_log2(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log2_dvec(), libis_zvec_log2_zvec(), libis_rvec_log2_rvec(), libis_cvec_log2_cvec()
 @else
 @brief 要素別の `log2(x)`。
 @param[in] x 型が d、z、r または c の入力配列。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 有限の実数入力に対する結果に NaN があれば配列全体を複素数で再計算する。未対応型では NULL を返す。
 @code{.c}
 array * result = libis_array_log2(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log2_dvec(), libis_zvec_log2_zvec(), libis_rvec_log2_rvec(), libis_cvec_log2_cvec()
 @endif
 */
array *libis_array_log2(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_log2_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log2_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_log2_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log2_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && libis_dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=libis_array_free(y); y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log2_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && libis_rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=libis_array_free(y); y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log2_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log10(x)`.
 @param[in] x Borrowed array of type d, z, r or c.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details If any finite real input produces NaN, the entire array is recomputed in complex arithmetic. Unsupported types give NULL.
 @code{.c}
 array * result = libis_array_log10(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log10_dvec(), libis_zvec_log10_zvec(), libis_rvec_log10_rvec(), libis_cvec_log10_cvec()
 @else
 @brief 要素別の `log10(x)`。
 @param[in] x 型が d、z、r または c の入力配列。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 有限の実数入力に対する結果に NaN があれば配列全体を複素数で再計算する。未対応型では NULL を返す。
 @code{.c}
 array * result = libis_array_log10(x);
 @endcode
 @see libis_array_allocate(), libis_dvec_log10_dvec(), libis_zvec_log10_zvec(), libis_rvec_log10_rvec(), libis_cvec_log10_cvec()
 @endif
 */
array *libis_array_log10(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=libis_array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_dvec_log10_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log10_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_log10_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log10_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && libis_dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=libis_array_free(y); y=libis_array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_zvec_log10_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && libis_rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=libis_array_free(y); y=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_log10_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Invert a square matrix.
 @param[in] x Square matrix of type r, c, R or C.
 @return NULL for empty, incompatible or unsupported inputs. Solver failure gives a NaN array. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_inv(x);
 @endcode
 @see libis_array_is_matrix(), libis_array_allocate(), libis_rmat_inv_rmat(), libis_cmat_inv_cmat(), libis_irmat_inv_irmat()
 @else
 @brief 正方行列の逆行列を計算。
 @param[in] x 型が r、c、R または C の正方行列。
 @return 空・形状不一致・未対応型は NULL。求解の失敗時は NaN 配列。libis_array_free() で解放。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_inv(x);
 @endcode
 @see libis_array_is_matrix(), libis_array_allocate(), libis_rmat_inv_rmat(), libis_cmat_inv_cmat(), libis_irmat_inv_irmat()
 @endif
 */
array *libis_array_inv(array *x)
{
  int dim[]={1,1};
  array *y=NULL;
  if(libis_array_is_empty(x)){ return y; }
  // 行列が正方行列の場合のみ
  dim[0]=ARRAY_M(x);
  dim[1]=ARRAY_N(x);
  if(y==NULL && libis_array_is_matrix(x) && dim[0]==dim[1]){
    if(ARRAY_TYPE(x)=='r'){ y=libis_array_allocate('r',2,dim); libis_rmat_inv_rmat(dim[0],ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=libis_array_allocate('c',2,dim); libis_cmat_inv_cmat(dim[0],ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=libis_array_allocate('R',2,dim); libis_irmat_inv_irmat(dim[0],ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_LD0(y),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=libis_array_allocate('C',2,dim); libis_icmat_inv_icmat(dim[0],ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_LD0(y),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_LD0(x)); }
  }
  return y;
}

/**
 @if en
 @brief Compute eigenvalues of a square matrix A.
 @param[in] A Square coefficient matrix.
 @return An owned column of eigenvalues, real if all imaginary parts vanish and complex otherwise. Return NULL unless A is a nonempty square matrix of type r or c. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = libis_array_eig(A);
 @endcode
 @see libis_array_is_matrix(), libis_array_allocate(), libis_reig_hqr(), libis_ceig_hqr(), libis_cvec_is_real()
 @else
 @brief 正方行列 A の固有値を計算。
 @param[in] A 正方行列。
 @return 固有値の列ベクトル。虚部がすべて零なら実数型、それ以外は複素数型。A が空でない型 r、c の正方行列でなければ NULL。libis_array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = libis_array_eig(A);
 @endcode
 @see libis_array_is_matrix(), libis_array_allocate(), libis_reig_hqr(), libis_ceig_hqr(), libis_cvec_is_real()
 @endif
 */
array *libis_array_eig(array *A)
{
  int ndim=2,dim[]={1,1};
  array *lambda=NULL,*tmp=NULL;
  if(A==NULL){ return lambda; }
  // 行列が正方行列の場合のみ
  if(libis_array_is_matrix(A) && ARRAY_M(A)>0 && ARRAY_M(A)==ARRAY_N(A) &&
     (ARRAY_TYPE(A)=='r' || ARRAY_TYPE(A)=='c')){
    dim[0]=ARRAY_M(A);
    lambda=libis_array_allocate('c',ndim,dim);
    if(ARRAY_TYPE(A)=='r'){ libis_reig_hqr(ARRAY_M(A),ARRAY_P0_C(lambda),ARRAY_P0_R(A),ARRAY_LD0(A),0); }
    if(ARRAY_TYPE(A)=='c'){ libis_ceig_hqr(ARRAY_M(A),ARRAY_P0_C(lambda),ARRAY_P0_C(A),ARRAY_LD0(A),0); }
    if(ARRAY_TYPE(lambda)=='c' && libis_cvec_is_real(ARRAY_M(A),ARRAY_P0_C(lambda))){
      tmp=libis_array_real(lambda);
      lambda=libis_array_free(lambda);
      lambda=tmp;
    }
  }
  return lambda;
}



/** @} */

///////////////////////////////////////////////

/** @name array型の２入力演算に関する関数 */
/** @{ */

/**
 @if en
 @brief Solve A X = B for square A.
 @param[in] A Square matrix of type r, c, R or C.
 @param[in] B Matrix of type r, c, R or C with as many rows as A.
 @return NULL for empty, incompatible or unsupported inputs. Solver failure gives a NaN array. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @warning A nonzero solver status sets the result to NaN.
 @code{.c}
 array * result = libis_array_lsolve(A, B);
 @endcode
 @see libis_array_allocate(), libis_rmat_lsolve_rmat_rmat(), libis_cmat_lsolve_cmat_cmat(), libis_cmat_lsolve_cmat_rmat(), libis_cmat_lsolve_rmat_cmat()
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] A 型が r、c、R または C の正方行列。
 @param[in] B A と行数が同じで型が r、c、R または C の右辺行列。
 @return 空・形状不一致・未対応型は NULL。求解の失敗時は NaN 配列。libis_array_free() で解放。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @warning 求解時の状態値が非ゼロなら結果を NaN にする。
 @code{.c}
 array * result = libis_array_lsolve(A, B);
 @endcode
 @see libis_array_allocate(), libis_rmat_lsolve_rmat_rmat(), libis_cmat_lsolve_cmat_cmat(), libis_cmat_lsolve_cmat_rmat(), libis_cmat_lsolve_rmat_cmat()
 @endif
 */
array *libis_array_lsolve(array *A, array *B)
{
  int info=0,m,n,dim[]={1,1};
  array *X=NULL;
  if(libis_array_is_empty(A) || libis_array_is_empty(B) ||
     !libis_array_is_matrix(A) || !libis_array_is_matrix(B)) return NULL;
  if(ARRAY_M(A)==ARRAY_N(A) && ARRAY_M(A)==ARRAY_M(B)){
    n=ARRAY_M(A); m=ARRAY_N(B); dim[0]=n; dim[1]=m;
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('r',2,dim); info=libis_rmat_lsolve_rmat_rmat(n,m,ARRAY_P0_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_lsolve_cmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_lsolve_cmat_rmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_lsolve_rmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
  }
  if(X!=NULL && info!=0){ libis_array_set_nan(X); }
  return X;
}

/**
 @if en
 @brief Solve X A = B for square A.
 @param[in] A Square matrix of type r, c, R or C.
 @param[in] B Matrix of type r, c, R or C with as many columns as A.
 @return NULL for empty, incompatible or unsupported inputs. Solver failure gives a NaN array. Release with libis_array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @warning A nonzero solver status sets the result to NaN.
 @code{.c}
 array * result = libis_array_rsolve(A, B);
 @endcode
 @see libis_array_allocate(), libis_rmat_rsolve_rmat_rmat(), libis_cmat_rsolve_cmat_cmat(), libis_cmat_rsolve_cmat_rmat(), libis_cmat_rsolve_rmat_cmat()
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] A 型が r、c、R または C の正方行列。
 @param[in] B A と列数が同じで型が r、c、R または C の右辺行列。
 @return 空・形状不一致・未対応型は NULL。求解の失敗時は NaN 配列。libis_array_free() で解放。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @warning 求解時の状態値が非ゼロなら結果を NaN にする。
 @code{.c}
 array * result = libis_array_rsolve(A, B);
 @endcode
 @see libis_array_allocate(), libis_rmat_rsolve_rmat_rmat(), libis_cmat_rsolve_cmat_cmat(), libis_cmat_rsolve_cmat_rmat(), libis_cmat_rsolve_rmat_cmat()
 @endif
 */
array *libis_array_rsolve(array *A, array *B)
{
  int info=0,m,n,dim[]={1,1};
  array *X=NULL;
  if(libis_array_is_empty(A) || libis_array_is_empty(B) ||
     !libis_array_is_matrix(A) || !libis_array_is_matrix(B)) return NULL;
  if(ARRAY_M(A)==ARRAY_N(A) && ARRAY_N(A)==ARRAY_N(B)){
    n=ARRAY_M(A); m=ARRAY_M(B); dim[0]=m; dim[1]=n;
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('r',2,dim); info=libis_rmat_rsolve_rmat_rmat(n,m,ARRAY_P0_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_rsolve_cmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_rsolve_cmat_rmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('c',2,dim); info=libis_cmat_rsolve_rmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('R',2,dim); info=libis_irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='r'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='C'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='c'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='R'){ X=libis_array_allocate('C',2,dim); info=libis_icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(X!=NULL && info!=0){ libis_array_set_nan(X); }
  }
  return X;
}

/**
 @if en
 @brief Right division, solving Z y = x for a square divisor.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details For scalar y, divide each element of x by y. Matrix solves require types r, c, R or C.
 @code{.c}
 array * result = libis_array_mrdivide(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_div(), libis_array_is_matrix(), libis_array_rsolve()
 @else
 @brief 右除算。正方の除数では Z y = x を解く。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details y がスカラーなら x の各要素を y で割る。行列の求解は型 r、c、R、C に対応する。
 @code{.c}
 array * result = libis_array_mrdivide(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_div(), libis_array_is_matrix(), libis_array_rsolve()
 @endif
 */
array *libis_array_mrdivide(array *x, array *y)
{
  array *z=NULL;
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){ z=libis_array_div(x,y); }
  if(z==NULL && libis_array_is_scalar(y))                      { z=libis_array_div(x,y); }
  if(z==NULL && libis_array_is_matrix(x) && libis_array_is_matrix(y) && ARRAY_M(y)==ARRAY_N(y) && ARRAY_N(x)==ARRAY_N(y)){ z=libis_array_rsolve(y,x); }
  return z;
}

/**
 @if en
 @brief Left division, solving x Z = y for a square divisor.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details For scalar x, divide each element of y by x. Matrix solves require types r, c, R or C.
 @code{.c}
 array * result = libis_array_mldivide(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_div(), libis_array_is_matrix(), libis_array_lsolve()
 @else
 @brief 左除算。正方の除数では x Z = y を解く。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details x がスカラーなら y の各要素を x で割る。行列の求解は型 r、c、R、C に対応する。
 @code{.c}
 array * result = libis_array_mldivide(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_div(), libis_array_is_matrix(), libis_array_lsolve()
 @endif
 */
array *libis_array_mldivide(array *x, array *y)
{
  array *z=NULL;
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){ z=libis_array_div(y,x); }
  if(z==NULL && libis_array_is_scalar(x))                      { z=libis_array_div(y,x); }
  if(z==NULL && libis_array_is_matrix(x) && libis_array_is_matrix(y) && ARRAY_M(x)==ARRAY_N(x) && ARRAY_M(x)==ARRAY_M(y)){ z=libis_array_lsolve(x,y); }
  return z;
}

/**
 @if en
 @brief Matrix product x y or scalar multiplication.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with libis_array_free().
 @details Nonscalar operands require types r, c, R or C and matching inner dimensions. Scalar multiplication uses libis_array_mul().
 @code{.c}
 array * result = libis_array_mmul(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_mul(), libis_array_is_matrix(), libis_array_allocate(), libis_rmat_mmul_rmat_rmat()
 @else
 @brief 行列積 x y またはスカラー倍。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、libis_array_free() で解放する。
 @details 両方が非スカラーの場合、型は r、c、R、C のいずれかとし、x の列数と y の行数を一致させる。スカラー倍には libis_array_mul() を用いる。
 @code{.c}
 array * result = libis_array_mmul(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_mul(), libis_array_is_matrix(), libis_array_allocate(), libis_rmat_mmul_rmat_rmat()
 @endif
 */
array *libis_array_mmul(array *x, array *y)
{
  int mx,nx,my,ny,dim[]={1,1};
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){ z=libis_array_mul(x,y); }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){ z=libis_array_mul(x,y); }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){ z=libis_array_mul(x,y); }
  // 行列の積が成立する場合
  mx=ARRAY_M(x);  nx=ARRAY_N(x);
  my=ARRAY_M(y);  ny=ARRAY_N(y);
  if(z==NULL && libis_array_is_matrix(x) && libis_array_is_matrix(y) && nx==my){
    dim[0]=mx; dim[1]=ny;
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('r',2,dim); libis_rmat_mmul_rmat_rmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',2,dim); libis_cmat_mmul_cmat_cmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('c',2,dim); libis_cmat_mmul_cmat_rmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',2,dim); libis_cmat_mmul_rmat_cmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ z=libis_array_allocate('R',2,dim); libis_irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('R',2,dim); libis_irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ z=libis_array_allocate('R',2,dim); libis_irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('C',2,dim); libis_icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(y),ARRAY_LD0(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x + y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned result for d, z, r, c, R or C with equal shapes or a scalar operand. Otherwise NULL. Release with libis_array_free().
 @details The result uses libis_array_get_inclusion_type(). The shape follows the nonscalar operand. Two scalars give a one-element vector.
 @code{.c}
 array * result = libis_array_add(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zadd_dz(), libis_zadd_zd()
 @else
 @brief 要素別の `x + y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return d, z, r, c, R, C の同形配列または片方がスカラーなら新規配列。ほかは NULL。libis_array_free() で解放する。
 @details 結果型は libis_array_get_inclusion_type() で決める。形状は非スカラーの入力に合わせる。両方がスカラーなら長さ 1 のベクトルを返す。
 @code{.c}
 array * result = libis_array_add(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zadd_dz(), libis_zadd_zd()
 @endif
 */
array *libis_array_add(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  char type=libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y));
  if(type=='-') return NULL;
  // 両方ともスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar(type);
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)+ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zadd_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=libis_zadd_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zadd_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_radd_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cadd_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_radd_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cadd_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_radd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cadd_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cadd_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cadd_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cadd_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cadd_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_iradd_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icadd_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_iradd_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icadd_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icadd_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icadd_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icadd_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icadd_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_add_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_add_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_add_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_add_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_add_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_add_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_add_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_add_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_add_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_add_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_add_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_add_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate(type,ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_add_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_add_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_add_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_add_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_add_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_add_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_add_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_add_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_add_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_add_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_add_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_add_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x - y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned result for d, z, r, c, R or C with equal shapes or a scalar operand. Otherwise NULL. Release with libis_array_free().
 @details The result uses libis_array_get_inclusion_type(). The shape follows the nonscalar operand. Two scalars give a one-element vector.
 @code{.c}
 array * result = libis_array_sub(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zsub_dz(), libis_zsub_zd()
 @else
 @brief 要素別の `x - y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return d, z, r, c, R, C の同形配列または片方がスカラーなら新規配列。ほかは NULL。libis_array_free() で解放する。
 @details 結果型は libis_array_get_inclusion_type() で決める。形状は非スカラーの入力に合わせる。両方がスカラーなら長さ 1 のベクトルを返す。
 @code{.c}
 array * result = libis_array_sub(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zsub_dz(), libis_zsub_zd()
 @endif
 */
array *libis_array_sub(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  char type=libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y));
  if(type=='-') return NULL;
  // 両方ともスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar(type);
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)-ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zsub_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=libis_zsub_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zsub_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rsub_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_csub_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rsub_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_csub_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_csub_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_csub_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_csub_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_csub_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_csub_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_csub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_csub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irsub_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icsub_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irsub_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icsub_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icsub_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icsub_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icsub_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icsub_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_sub_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_sub_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_sub_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_sub_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_sub_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_sub_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_sub_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_sub_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_sub_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_sub_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_sub_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_sub_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_sub_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_sub_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_sub_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_sub_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_sub_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_sub_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_sub_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_sub_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_sub_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_sub_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_sub_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_sub_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x * y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned result for d, z, r, c, R or C with equal shapes or a scalar operand. Otherwise NULL. Release with libis_array_free().
 @details The result uses libis_array_get_inclusion_type(). The shape follows the nonscalar operand. Two scalars give a one-element vector.
 @code{.c}
 array * result = libis_array_mul(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zmul_dz(), libis_zmul_zd()
 @else
 @brief 要素別の `x * y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return d, z, r, c, R, C の同形配列または片方がスカラーなら新規配列。ほかは NULL。libis_array_free() で解放する。
 @details 結果型は libis_array_get_inclusion_type() で決める。形状は非スカラーの入力に合わせる。両方がスカラーなら長さ 1 のベクトルを返す。
 @code{.c}
 array * result = libis_array_mul(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zmul_dz(), libis_zmul_zd()
 @endif
 */
array *libis_array_mul(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  char type=libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y));
  if(type=='-') return NULL;
  // 両方ともスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar(type);
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)*ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zmul_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=libis_zmul_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zmul_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rmul_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cmul_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rmul_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cmul_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cmul_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cmul_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cmul_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cmul_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cmul_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irmul_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icmul_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irmul_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icmul_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icmul_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icmul_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icmul_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icmul_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_mul_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_mul_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_mul_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_mul_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_mul_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_mul_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_mul_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_mul_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_mul_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_mul_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_mul_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_mul_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_mul_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_mul_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_mul_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_mul_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_mul_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_mul_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_mul_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_mul_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_mul_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_mul_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_mul_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_mul_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x / y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned result for d, z, r, c, R or C with equal shapes or a scalar operand. Otherwise NULL. Release with libis_array_free().
 @details The result uses libis_array_get_inclusion_type(). The shape follows the nonscalar operand. Two scalars give a one-element vector.
 @code{.c}
 array * result = libis_array_div(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zdiv_dz(), libis_zdiv_zd()
 @else
 @brief 要素別の `x / y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return d, z, r, c, R, C の同形配列または片方がスカラーなら新規配列。ほかは NULL。libis_array_free() で解放する。
 @details 結果型は libis_array_get_inclusion_type() で決める。形状は非スカラーの入力に合わせる。両方がスカラーなら長さ 1 のベクトルを返す。
 @code{.c}
 array * result = libis_array_div(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_array_get_inclusion_type(), libis_zdiv_dz(), libis_zdiv_zd()
 @endif
 */
array *libis_array_div(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  char type=libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y));
  if(type=='-') return NULL;
  // 両方ともスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar(type);
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)/ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zdiv_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=libis_zdiv_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=libis_zdiv_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rdiv_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cdiv_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rdiv_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cdiv_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cdiv_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cdiv_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cdiv_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cdiv_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cdiv_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irdiv_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icdiv_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irdiv_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icdiv_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icdiv_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icdiv_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icdiv_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icdiv_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_div_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_div_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_div_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_div_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_div_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_div_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_div_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_div_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_div_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_div_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_div_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_div_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x))
  {
    z=libis_array_allocate(type,ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  libis_dvec_div_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  libis_zvec_div_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  libis_zvec_div_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  libis_rvec_div_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  libis_rvec_div_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  libis_cvec_div_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  libis_cvec_div_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  libis_cvec_div_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  libis_cvec_div_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_irvec_div_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_icvec_div_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_icvec_div_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x^y`.
 @param[in] x Base array of type r or c.
 @param[in] y Exponent array of type r or c. Use matching shapes or one scalar.
 @return Owned result or NULL for unsupported inputs. Release with libis_array_free().
 @details If any finite real pair produces NaN, the entire result is recomputed in complex arithmetic.
 @code{.c}
 array * result = libis_array_pow(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_rpow_rr(), libis_cpow_rc(), libis_cpow_cr()
 @else
 @brief 要素別の `x^y`。
 @param[in] x 底を格納した型 r または c の配列。
 @param[in] y 指数を格納した型 r または c の配列。同形または一方をスカラーとする。
 @return 結果の新規配列。未対応の入力では NULL。libis_array_free() で解放する。
 @details 有限な実数の組に対する結果に NaN があれば配列全体を複素数で再計算する。
 @code{.c}
 array * result = libis_array_pow(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_rpow_rr(), libis_cpow_rc(), libis_cpow_cr()
 @endif
 */
array *libis_array_pow(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL){
    if(libis_array_is_scalar(x) && libis_array_is_scalar(y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate_scalar('r'); libis_rpow_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate_scalar('c'); libis_cpow_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate_scalar('c'); libis_cpow_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate_scalar('c'); libis_cpow_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    }
    // サイズが同じ場合
    else if(libis_array_same_dim_check(x,y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_pow_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    }
    // yがスカラーの場合
    else if(libis_array_is_scalar(y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_rvec_pow_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); libis_cvec_pow_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    }
    // xがスカラーの場合
    else if(libis_array_is_scalar(x)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_rvec_pow_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_cvec_pow_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_cvec_pow_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); libis_cvec_pow_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    }
  }
  if(z!=NULL){
    // 両方ともスカラーの場合
    if(libis_array_is_scalar(x) && libis_array_is_scalar(y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && libis_ris_nan(ARRAY_RVEC0(z,0)) && libis_ris_finite(ARRAY_RVEC0(x,0)) && libis_ris_finite(ARRAY_RVEC0(y,0))){
      z=libis_array_free(z);
      z=libis_array_allocate_scalar('c');
      libis_cpow_rr(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0));
    }
    // サイズが同じ場合
    if(libis_array_same_dim_check(x,y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && libis_rvec_has_nan_finite_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y))){
      z=libis_array_free(z);
      z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));
      libis_cvec_pow_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_R(y));
    }
    // yがスカラーの場合
    if(libis_array_is_scalar(y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && libis_ris_finite(ARRAY_RVEC0(y,0)) && libis_rvec_has_nan_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x))){
      z=libis_array_free(z);
      z=libis_array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));
      libis_cvec_pow_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]);
    }
    // xがスカラーの場合
    if(libis_array_is_scalar(x) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && libis_ris_finite(ARRAY_RVEC0(x,0)) && libis_rvec_has_nan_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y))){
      z=libis_array_free(z);
      z=libis_array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y));
      libis_cvec_pow_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y));
    }
  }
  return z;
}

/** @} */

///////////////////////////////////////////////

/** @name array型の３入力演算に関する関数 */
/** @{ */
/** @} */


///////////////////////////////////////////////

/** @name array型の比較判定に関する関数 */
/** @{ */

/**
 @if en
 @brief Build an integer mask for `x == y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_eq(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_eq_dd(), libis_eq_dz(), libis_eq_zd()
 @else
 @brief 要素ごとに `x == y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_eq(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_eq_dd(), libis_eq_dz(), libis_eq_zd()
 @endif
 */
array *libis_array_eq(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_eq_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_eq_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_eq_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_eq_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_eq_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_eq_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_eq_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_eq_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_eq_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_eq_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_eq_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_eq_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_eq_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_eq_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_eq_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_eq_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_eq_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_eq_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_eq_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_eq_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_eq_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_eq_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_eq_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_eq_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_eq_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_eq_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_eq_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_eq_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_eq_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_eq_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_eq_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_eq_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_eq_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_eq_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_eq_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_eq_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_eq_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_eq_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_eq_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_eq_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_eq_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_eq_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_eq_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_eq_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_eq_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_eq_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_eq_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_eq_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_eq_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_eq_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Build an integer mask for `x != y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_ne(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_ne_dd(), libis_ne_dz(), libis_ne_zd()
 @else
 @brief 要素ごとに `x != y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_ne(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_ne_dd(), libis_ne_dz(), libis_ne_zd()
 @endif
 */
array *libis_array_ne(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ne_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ne_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ne_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ne_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ne_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ne_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ne_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ne_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ne_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ne_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ne_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ne_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ne_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ne_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ne_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ne_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ne_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ne_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ne_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ne_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ne_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ne_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ne_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ne_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ne_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ne_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ne_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ne_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ne_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ne_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ne_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ne_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ne_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ne_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ne_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ne_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ne_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ne_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ne_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ne_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ne_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ne_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ne_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ne_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ne_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ne_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ne_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ne_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ne_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ne_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Build an integer mask for `x > y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_gt(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_gt_dd(), libis_gt_dz(), libis_gt_zd()
 @else
 @brief 要素ごとに `x > y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_gt(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_gt_dd(), libis_gt_dz(), libis_gt_zd()
 @endif
 */
array *libis_array_gt(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_gt_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_gt_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_gt_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_gt_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_gt_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_gt_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_gt_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_gt_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_gt_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_gt_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_gt_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_gt_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_gt_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_gt_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_gt_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_gt_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_gt_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_gt_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_gt_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_gt_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_gt_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_gt_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_gt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_gt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_gt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_gt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_gt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_gt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_gt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_gt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_gt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_gt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_gt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_gt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_gt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_gt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_gt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_gt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_gt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_gt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_gt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_gt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_lt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_lt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_lt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_lt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Build an integer mask for `x >= y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_ge(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_ge_dd(), libis_ge_dz(), libis_ge_zd()
 @else
 @brief 要素ごとに `x >= y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_ge(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_ge_dd(), libis_ge_dz(), libis_ge_zd()
 @endif
 */
array *libis_array_ge(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_ge_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_ge_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ge_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ge_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ge_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ge_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ge_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ge_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ge_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ge_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ge_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ge_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ge_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ge_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ge_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ge_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ge_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ge_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ge_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ge_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ge_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ge_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ge_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ge_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ge_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ge_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ge_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ge_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ge_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ge_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ge_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ge_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ge_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ge_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ge_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ge_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ge_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ge_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ge_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ge_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ge_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ge_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_le_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_le_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_le_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_le_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}


/**
 @if en
 @brief Build an integer mask for `x < y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_lt(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_lt_dd(), libis_lt_dz(), libis_lt_zd()
 @else
 @brief 要素ごとに `x < y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_lt(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_lt_dd(), libis_lt_dz(), libis_lt_zd()
 @endif
 */
array *libis_array_lt(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_lt_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_lt_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_lt_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_lt_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_lt_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_lt_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_lt_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_lt_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_lt_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_lt_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_lt_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_lt_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_lt_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_lt_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_lt_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_lt_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_lt_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_lt_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_lt_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_lt_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_lt_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_lt_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_lt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_lt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_lt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_lt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_lt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_lt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_lt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_lt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_lt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_lt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_lt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_lt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_lt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_lt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_lt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_lt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_lt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_lt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_lt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_lt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_lt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_lt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_lt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_lt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_gt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_gt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_gt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_gt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_gt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_gt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_gt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_gt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Build an integer mask for `x <= y` element by element.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Input types d, z, r, c, R and C are supported. Use matching shapes or one scalar. Return NULL for unsupported inputs. Release with libis_array_free().
 @details Each entry is 1 for true and 0 for false. Scalar operands are compared against each element of the other array.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = libis_array_le(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_le_dd(), libis_le_dz(), libis_le_zd()
 @else
 @brief 要素ごとに `x <= y` を判定し、真を 1、偽を 0 とする整数配列を作る。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 対応型は d, z, r, c, R, C。同形または一方がスカラー。未対応なら NULL。結果は libis_array_free() で解放する。
 @details 各要素は真なら 1、偽なら 0。スカラーはもう一方の配列の各要素と比較する。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = libis_array_le(x, y);
 @endcode
 @see libis_array_is_scalar(), libis_array_allocate_scalar(), libis_le_dd(), libis_le_dz(), libis_le_zd()
 @endif
 */
array *libis_array_le(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(libis_array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y))=='-') return NULL;
  // 両方がスカラーの場合
  if(z==NULL && libis_array_is_scalar(x) && libis_array_is_scalar(y)){
    z=libis_array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=libis_le_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=libis_le_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=libis_le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=libis_le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=libis_le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=libis_le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && libis_array_same_dim_check(x,y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_le_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_le_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_le_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_le_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_le_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_le_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_le_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_le_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_le_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_le_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_le_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_le_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_le_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_le_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_le_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_le_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_le_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_le_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_le_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_le_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && libis_array_is_scalar(y)){
    z=libis_array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_le_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_le_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_le_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_le_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_le_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_le_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_le_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_le_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_le_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_le_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_le_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_le_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_le_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_le_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_le_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_le_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_le_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_le_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_le_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_le_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_le_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_le_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_le_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_le_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && libis_array_is_scalar(x)){
    z=libis_array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ libis_ge_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ libis_ge_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ libis_ge_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ libis_ge_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ libis_ge_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ libis_ge_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ libis_ge_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ libis_ge_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ libis_ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ libis_ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}


/** @} */

///////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */




//EOF
