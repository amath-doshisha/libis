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
 @brief 配列型arrayに関する関数の定義
 @details
 type='s':文字列 ← (get_char/get_*) → 'i','d','z','r','c','R','C'
 
 type='i':整数
 　 ⇅ (get_int/get_doubel)
 type='d':倍精度実数  ←(get_double/get_multi)→  type='r':倍精度実数 ←(get_multi/get_imulti)→ type='R':倍精度実数の機械区間
 　 ⇅ (get_real/get_complex)                     ⇅ (get_real/get_complex)                   ⇅ (get_real/get_complex)
 type='z':倍精度実数  ←(get_double/get_multi)→  type='c':倍精度実数 ←(get_multi/get_imulti)→ type='C':倍精度実数の機械区間
 
 all←(get)→all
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
 @brief Allocate an array of the given type and shape.
 @param[in] type Array type code.
 @param[in] ndim Rank.
 @param[in] dim Axis lengths, ndim entries.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine. Failure path: LIBIS_FAIL.
 @code{.c}
 array * result = array_allocate(type, ndim, dim);
 @endcode
 @see array_type_check(), array_free()
 @else
 @brief 型と形状を指定して配列を確保。
 @param[in] type 配列の型記号。
 @param[in] ndim 次元数。
 @param[in] dim ndim 個の軸長。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 array * result = array_allocate(type, ndim, dim);
 @endcode
 @see array_type_check(), array_free()
 @endif
 */
array *array_allocate(int type, int ndim, int *dim)
{
  if(!array_type_check(type) || ndim<0 || (size_t)ndim>SIZE_MAX/sizeof(int)) LIBIS_FAIL();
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
  array_free(x);
  LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate one element with shape [1].
 @param[in] type Array type code.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_allocate_scalar(type);
 @endcode
 @see array.c
 @else
 @brief 形状 [1] のスカラーを確保。
 @param[in] type 配列の型記号。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_allocate_scalar(type);
 @endcode
 @see array.c
 @endif
 */
array *array_allocate_scalar(int type)
{
  int dim[]={1};
  return array_allocate(type,1,dim);
}

/**
 @if en
 @brief Release the array and its element storage.
 @param[in,out] x Owned array to modify or release.
 @return NULL.
 @details All aliases become invalid. No rounding.
 @code{.c}
 array * result = array_free(x);
 @endcode
 @see avec_free(), svec_free(), ivec_free(), dvec_free(), zvec_free()
 @else
 @brief 要素領域と配列を解放。
 @param[in,out] x 処理対象の所有配列。
 @return NULL。
 @details 別名参照は無効になる。丸めなし。
 @code{.c}
 array * result = array_free(x);
 @endcode
 @see avec_free(), svec_free(), ivec_free(), dvec_free(), zvec_free()
 @endif
 */
array *array_free(array *x)
{
  if(x==NULL){ return NULL; }
  if(ARRAY_TYPE(x)=='a'){ ARRAY_P0(x)=avec_free(ARRAY_SIZE(x),ARRAY_P0_A(x)); }
  if(ARRAY_TYPE(x)=='s'){ ARRAY_P0(x)=svec_free(ARRAY_SIZE(x),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ ARRAY_P0(x)=ivec_free(ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ ARRAY_P0(x)=dvec_free(ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ ARRAY_P0(x)=zvec_free(ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ ARRAY_P0(x)=rvec_free(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ ARRAY_P0(x)=cvec_free(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ ARRAY_P0(x)=rvec_free(ARRAY_SIZE(x),ARRAY_P0_R(x)); ARRAY_P1(x)=rvec_free(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ ARRAY_P0(x)=cvec_free(ARRAY_SIZE(x),ARRAY_P0_C(x)); ARRAY_P1(x)=cvec_free(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
  ARRAY_LD_P(x)=ivec_free(ARRAY_LD_P(x));
  ARRAY_DIM_P(x)=ivec_free(ARRAY_DIM_P(x));
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief Allocate an array of n array pointers.
 @param[in] n Pointer count.
 @return Release the owned pointer vector with avec_free().
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 array ** result = avec_allocate(n);
 @endcode
 @see array.c
 @else
 @brief 配列ポインタ n 個を確保。
 @param[in] n ポインタ数。
 @return 返されたポインタ列は avec_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 array ** result = avec_allocate(n);
 @endcode
 @see array.c
 @endif
 */
array **avec_allocate(int n)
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
 @param[in,out] x Owned array to modify or release.
 @return NULL.
 @details All aliases become invalid. No rounding.
 @code{.c}
 array ** result = avec_free(n, x);
 @endcode
 @see array_free()
 @else
 @brief 配列群とポインタ領域を解放。
 @param[in] n ポインタ数。
 @param[in,out] x 処理対象の所有配列。
 @return NULL。
 @details 別名参照は無効になる。丸めなし。
 @code{.c}
 array ** result = avec_free(n, x);
 @endcode
 @see array_free()
 @endif
 */
array **avec_free(int n, array **x)
{  
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){
    if(x[i]!=NULL){  x[i]=array_free(x[i]); }
  }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief Copy elements into new storage of the same shape.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_copy(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), zvec_copy_zvec()
 @else
 @brief 同じ形状の新規領域に要素をコピー。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_copy(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), zvec_copy_zvec()
 @endif
 */
array *array_copy(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate(ARRAY_TYPE(x),ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(y)=='s'){ svec_copy(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(y)=='i'){ ivec_copy(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(y)=='d'){ dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(y)=='z'){ zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(y)=='r'){ rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(y)=='c'){ cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(y)=='R'){ rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P1_R(y),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(y)=='C'){ cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P1_C(y),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Duplicate the array, cloning multiprecision entries.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_clone(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), zvec_copy_zvec()
 @else
 @brief 多倍長要素の精度も含め配列を複製。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_clone(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), zvec_copy_zvec()
 @endif
 */
array *array_clone(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate(ARRAY_TYPE(x),ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(y)=='s'){ svec_copy (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(y)=='i'){ ivec_copy (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(y)=='d'){ dvec_copy_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(y)=='z'){ zvec_copy_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(y)=='r'){ rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(y)=='c'){ cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(y)=='R'){ rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); rvec_clone_rvec(ARRAY_SIZE(y),ARRAY_P1_R(y),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(y)=='C'){ cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); cvec_clone_cvec(ARRAY_SIZE(y),ARRAY_P1_C(y),ARRAY_P1_C(x)); }
  return y;
}

/** @} */

///////////////////////////////////////////////

/** @name array型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Fill with the double y.
 @param[in,out] x Owned array to modify or release.
 @param[in] y Fill value.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_all_d(x, y);
 @endcode
 @see svec_set_all_d(), ivec_set_all(), dvec_set_all_d(), zvec_set_all_d(), rvec_set_all_d()
 @else
 @brief 倍精度実数 y で埋める。
 @param[in,out] x 処理対象の所有配列。
 @param[in] y 設定値。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_all_d(x, y);
 @endcode
 @see svec_set_all_d(), ivec_set_all(), dvec_set_all_d(), zvec_set_all_d(), rvec_set_all_d()
 @endif
 */
void array_set_all_d(array *x, double y)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_all_d(ARRAY_AVEC(x,i),y); } }
  else if(ARRAY_TYPE(x)=='s'){ svec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_S(x),y,"%.7g"); }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_all  (ARRAY_SIZE(x),ARRAY_P0_I(x),(int)y); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_all_d  (ARRAY_SIZE(x),ARRAY_P0_D(x),y); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_Z(x),y); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_R(x),y); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_C(x),y); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_R(x),y); rvec_set_all_d(ARRAY_SIZE(x),ARRAY_P1_R(x),y); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_all_d(ARRAY_SIZE(x),ARRAY_P0_C(x),y); cvec_set_all_d(ARRAY_SIZE(x),ARRAY_P1_C(x),y); }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_zeros(x);
 @endcode
 @see svec_set_all(), ivec_set_zeros(), dvec_set_zeros(), zvec_set_zeros(), rvec_set_zeros()
 @else
 @brief ゼロで埋める。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_zeros(x);
 @endcode
 @see svec_set_all(), ivec_set_zeros(), dvec_set_zeros(), zvec_set_zeros(), rvec_set_zeros()
 @endif
 */
void array_set_zeros(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_zeros(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ svec_set_all  (ARRAY_SIZE(x),ARRAY_P0_S(x),"0"); }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_R(x)); rvec_set_zeros(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_C(x)); cvec_set_zeros(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Fill with ones.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_ones(x);
 @endcode
 @see svec_set_all(), ivec_set_ones(), dvec_set_ones(), zvec_set_ones(), rvec_set_ones()
 @else
 @brief 1 で埋める。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_ones(x);
 @endcode
 @see svec_set_all(), ivec_set_ones(), dvec_set_ones(), zvec_set_ones(), rvec_set_ones()
 @endif
 */
void array_set_ones(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_ones(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ svec_set_all (ARRAY_SIZE(x),ARRAY_P0_S(x),"1"); }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_ones(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_R(x)); rvec_set_ones(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_ones(ARRAY_SIZE(x),ARRAY_P0_C(x)); cvec_set_ones(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Set NaN where supported.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_nan(x);
 @endcode
 @see svec_set_all(), ivec_set_zeros(), dvec_set_nan(), zvec_set_nan(), rvec_set_nan()
 @else
 @brief 対応する型に NaN を設定。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_nan(x);
 @endcode
 @see svec_set_all(), ivec_set_zeros(), dvec_set_nan(), zvec_set_nan(), rvec_set_nan()
 @endif
 */
void array_set_nan(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_nan(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ svec_set_all  (ARRAY_SIZE(x),ARRAY_P0_S(x),"NaN"); }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_zeros(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_R(x)); rvec_set_nan(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_nan  (ARRAY_SIZE(x),ARRAY_P0_C(x)); cvec_set_nan(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}

/**
 @if en
 @brief Set infinity where supported.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_inf(x);
 @endcode
 @see svec_set_all(), ivec_set_all(), dvec_set_inf(), zvec_set_inf(), rvec_set_inf()
 @else
 @brief 対応する型に無限大を設定。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_inf(x);
 @endcode
 @see svec_set_all(), ivec_set_all(), dvec_set_inf(), zvec_set_inf(), rvec_set_inf()
 @endif
 */
void array_set_inf(array *x)
{
  int i;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_inf(ARRAY_AVEC(x,i)); } }
  else if(ARRAY_TYPE(x)=='s'){ svec_set_all(ARRAY_SIZE(x),ARRAY_P0_S(x),"Inf"); }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_all(ARRAY_SIZE(x),ARRAY_P0_I(x),((int)1)<<(8*(sizeof(int)-1))); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_D(x),1); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_Z(x),1,1); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_R(x),1); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_C(x),1,1); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_R(x),1); rvec_set_inf(ARRAY_SIZE(x),ARRAY_P1_R(x),1); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_inf(ARRAY_SIZE(x),ARRAY_P0_C(x),1,1); cvec_set_inf(ARRAY_SIZE(x),ARRAY_P1_C(x),1,1); }
}

/**
 @if en
 @brief Generate random entries with scale a1-a0 and offset a0.
 @param[in,out] x Owned array to modify or release.
 @param[in] a0 Start.
 @param[in] a1 End.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_rand(x, a0, a1);
 @endcode
 @see ivec_allocate(), ivec_set_rand(), svec_set_si(), ivec_free(), dvec_set_rand()
 @else
 @brief 倍率 a1−a0、オフセット a0 で乱数を生成。
 @param[in,out] x 処理対象の所有配列。
 @param[in] a0 始点。
 @param[in] a1 終点。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_rand(x, a0, a1);
 @endcode
 @see ivec_allocate(), ivec_set_rand(), svec_set_si(), ivec_free(), dvec_set_rand()
 @endif
 */
void array_set_rand(array *x, double a0, double a1)
{
  int i,*y=NULL;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_rand(ARRAY_AVEC(x,i),a0,a1); } }
  else if(ARRAY_TYPE(x)=='s'){
    y=ivec_allocate(ARRAY_SIZE(x));
    ivec_set_rand(ARRAY_SIZE(x),y,a0,a1);
    svec_set_si(ARRAY_SIZE(x),ARRAY_P0_S(x),y);
    y=ivec_free(y);
  }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_rand(ARRAY_SIZE(x),ARRAY_P0_I(x),a0,a1); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_D(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_Z(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_R(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_C(x),a1-a0,a0); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_R(x),a1-a0,a0); rvec_copy_rvec(ARRAY_SIZE(x),ARRAY_P1_R(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_rand(ARRAY_SIZE(x),ARRAY_P0_C(x),a1-a0,a0); cvec_copy_cvec(ARRAY_SIZE(x),ARRAY_P1_C(x),ARRAY_P0_C(x)); }
}

/**
 @if en
 @brief Fill in storage order with a grid of indices.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_grid(x);
 @endcode
 @see ivec_allocate(), ivec_set_grid(), svec_set_si(), ivec_free(), dvec_set_grid()
 @else
 @brief 格納順に格子点番号を設定。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_grid(x);
 @endcode
 @see ivec_allocate(), ivec_set_grid(), svec_set_si(), ivec_free(), dvec_set_grid()
 @endif
 */
void array_set_grid(array *x)
{
  int i,*y=NULL;
  if(x==NULL){ return; }
  if(ARRAY_TYPE(x)=='a'){ for(i=0; i<ARRAY_SIZE(x); i++){ array_set_grid(ARRAY_AVEC(x,i)); } }
  if(ARRAY_TYPE(x)=='s'){
    y=ivec_allocate(ARRAY_SIZE(x));
    ivec_set_grid(ARRAY_SIZE(x),y);
    svec_set_si(ARRAY_SIZE(x),ARRAY_P0_S(x),y);
    y=ivec_free(y);
  }
  else if(ARRAY_TYPE(x)=='i'){ ivec_set_grid(ARRAY_SIZE(x),ARRAY_P0_I(x)); }
  else if(ARRAY_TYPE(x)=='d'){ dvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  else if(ARRAY_TYPE(x)=='z'){ zvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  else if(ARRAY_TYPE(x)=='r'){ rvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  else if(ARRAY_TYPE(x)=='c'){ cvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  else if(ARRAY_TYPE(x)=='R'){ rvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_R(x)); rvec_set_grid(ARRAY_SIZE(x),ARRAY_P1_R(x)); }
  else if(ARRAY_TYPE(x)=='C'){ cvec_set_grid(ARRAY_SIZE(x),ARRAY_P0_C(x)); cvec_set_grid(ARRAY_SIZE(x),ARRAY_P1_C(x)); }
}


/**
 @if en
 @brief Initialize an identity pattern.
 @param[in,out] x Owned array to modify or release.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_set_eye(x);
 @endcode
 @see array_is_matrix(), rmat_set_eye(), cmat_set_eye()
 @else
 @brief 単位行列のパターンを設定。
 @param[in,out] x 処理対象の所有配列。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_set_eye(x);
 @endcode
 @see array_is_matrix(), rmat_set_eye(), cmat_set_eye()
 @endif
 */
void array_set_eye(array *x)
{
  if(x==NULL){ return; }
  if(array_is_matrix(x)){
    if(ARRAY_TYPE(x)=='r'){ rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='c'){ cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='R'){ rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x),ARRAY_LD0(x)); rmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P1_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='C'){ cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x),ARRAY_LD0(x)); cmat_set_eye(ARRAY_M(x),ARRAY_N(x),ARRAY_P1_C(x),ARRAY_LD0(x)); }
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
 int result = array_type_check(type);
 @endcode
 @see array.c
 @else
 @brief 型記号 a, s, i, d, z, r, c, R, C の判定。
 @param[in] type 配列の型記号。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_type_check(type);
 @endcode
 @see array.c
 @endif
 */
int array_type_check(int type)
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
 int result = array_is_empty(x);
 @endcode
 @see array.c
 @else
 @brief NULL、次元数・要素数の非正値、格納領域の欠落を判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_is_empty(x);
 @endcode
 @see array.c
 @endif
 */
int array_is_empty(array *x)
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
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = array_same_dim_check(x, y);
 @endcode
 @see array.c
 @else
 @brief 大きい方の次元数まで各軸長を比較。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_same_dim_check(x, y);
 @endcode
 @see array.c
 @endif
 */
int array_same_dim_check(array *x, array *y)
{
  int n,i;
  if(x==NULL || y==NULL){ return 0; }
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
 @return Count dimensions after dropping trailing singleton axes.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = array_get_ndim(x);
 @endcode
 @see array.c
 @else
 @brief 末尾の長さ 1 の軸を除いた次元数。
 @param[in] x 呼出側所有の入力配列 x。
 @return 末尾の長さ 1 の軸を除いた次元数。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_get_ndim(x);
 @endcode
 @see array.c
 @endif
 */
int array_get_ndim(array *x)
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
 @return Count matching leading axes if all remaining axes of x are singleton.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = array_get_subdim(x, y);
 @endcode
 @see array_get_ndim()
 @else
 @brief x の残りの軸長がすべて 1 の場合に先頭の一致軸数を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return x の残りの軸長がすべて 1 の場合に先頭の一致軸数を計算。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_get_subdim(x, y);
 @endcode
 @see array_get_ndim()
 @endif
 */
int array_get_subdim(array *x, array *y)
{
  int k,i,n;
  if(x==NULL || y==NULL){ return 0; }
  n=array_get_ndim(y);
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
 @brief Test whether compared lengths agree or either is one.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @warning Loop length is max(ARRAY_NDIM(x), ARRAY_N(y)). The second quantity is a column count.
 @code{.c}
 int result = array_compatible_dim_check(x, y);
 @endcode
 @see array.c
 @else
 @brief 比較する各軸長が同じか一方が 1 かを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @warning 反復数は max(ARRAY_NDIM(x), ARRAY_N(y))。第2項は列数。
 @code{.c}
 int result = array_compatible_dim_check(x, y);
 @endcode
 @see array.c
 @endif
 */
int array_compatible_dim_check(array * x, array *y)
{
  int i,n;
  n=MAX2(ARRAY_NDIM(x),ARRAY_N(y));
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
 @brief Take the larger extent on each compared axis.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return Owned extents. Release with ivec_free().
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @warning Loop length is max(ARRAY_NDIM(x), ARRAY_N(y)). The second quantity is a column count.
 @code{.c}
 int * result = array_get_inclusion_dim(x, y);
 @endcode
 @see ivec_allocate()
 @else
 @brief 比較する各軸で長い方の寸法を選択。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 呼出側所有の寸法列。ivec_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @warning 反復数は max(ARRAY_NDIM(x), ARRAY_N(y))。第2項は列数。
 @code{.c}
 int * result = array_get_inclusion_dim(x, y);
 @endcode
 @see ivec_allocate()
 @endif
 */
int *array_get_inclusion_dim(array * x, array *y)
{
  int i,n,*dim=NULL;
  n=MAX2(ARRAY_NDIM(x),ARRAY_N(y));
  dim=ivec_allocate(n);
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
 char result = array_get_inclusion_type(x, y);
 @endcode
 @see array.c
 @else
 @brief 二つの型記号の共通型を取得。
 @param[in] x 型記号。
 @param[in] y 型記号。
 @return 型記号。未対応ならハイフン。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 char result = array_get_inclusion_type(x, y);
 @endcode
 @see array.c
 @endif
 */
char array_get_inclusion_type(char x, char y)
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
 @brief Test that every axis has length one.
 @param[in] x Borrowed input array x.
 @return 1 for true and 0 for false.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = array_is_scalar(x);
 @endcode
 @see array.c
 @else
 @brief 全軸の長さが 1 かを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_is_scalar(x);
 @endcode
 @see array.c
 @endif
 */
int array_is_scalar(array *x)
{
  int i;
  if(x==NULL){ return 0; }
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
 int result = array_is_vector(x);
 @endcode
 @see array.c
 @else
 @brief 末尾の長さ 1 の軸を許し、一次元・行・列ベクトルを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_is_vector(x);
 @endcode
 @see array.c
 @endif
 */
int array_is_vector(array *x)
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
 int result = array_is_matrix(x);
 @endcode
 @see array.c
 @else
 @brief 次元数が正で第3軸以降がすべて長さ 1 かを判定。
 @param[in] x 呼出側所有の入力配列 x。
 @return 真なら 1、偽なら 0。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_is_matrix(x);
 @endcode
 @see array.c
 @endif
 */
int array_is_matrix(array *x)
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
 @brief Print array information.
 @param[in] x Borrowed input array x.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_put(x);
 @endcode
 @see ivec_put(), mpfr_printf()
 @else
 @brief 配列情報を表示。
 @param[in] x 呼出側所有の入力配列 x。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_put(x);
 @endcode
 @see ivec_put(), mpfr_printf()
 @endif
 */
void array_put(array *x)
{
  int i;
  if(x==NULL){ printf("array_struct: NULL\n"); return; }
  printf("array_struct {\n");
  printf("  type: '%c'\n",ARRAY_TYPE(x));
  printf("  size: %d\n",ARRAY_SIZE(x));
  printf("  ndim: %d\n",ARRAY_NDIM(x));
  if(ARRAY_DIM_P(x)==NULL){ printf("  dim: NULL\n"); }
  else                    { printf("  dim: ["); ivec_put(ARRAY_NDIM(x),ARRAY_DIM_P(x),","); printf("]\n"); }
  if(ARRAY_LD_P(x)==NULL){ printf("  LD: NULL\n"); }
  else                   { printf("  LD:  ["); ivec_put(ARRAY_NDIM(x),ARRAY_LD_P(x),","); printf("]\n"); }
  printf("  p0: %p\n",ARRAY_P0(x));
  printf("  p1: %p\n",ARRAY_P1(x));
  printf("}\n");
  for(i=0; i<ARRAY_SIZE(x); i++){
    if(ARRAY_TYPE(x)=='a'){
      printf("array[%d]=",i);
      if(ARRAY_AVEC(x,i)==NULL){ printf("NULL\n"); }
      else{
        printf("array('%c',%d,[",ARRAY_TYPE(ARRAY_AVEC(x,i)),ARRAY_NDIM(ARRAY_AVEC(x,i)));
        ivec_put(ARRAY_NDIM(ARRAY_AVEC(x,i)),ARRAY_DIM_P(ARRAY_AVEC(x,i)),",");
        printf("])\n");
      }
    }
    else if(ARRAY_TYPE(x)=='s'){ printf("array[%d]=%s\n",i,ARRAY_SVEC(x,i)); }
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
 @param[in] format Format string.
 @param[in] digits Digit count.
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value.
 @code{.c}
 array_print(x, name, format, digits);
 @endcode
 @see array_is_empty(), ivec_allocate(), array_get_index(), ivec_put(), svec_print()
 @else
 @brief 名前と書式を指定して配列を表示。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] name 表示名。
 @param[in] format 書式文字列。
 @param[in] digits 桁数。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。
 @code{.c}
 array_print(x, name, format, digits);
 @endcode
 @see array_is_empty(), ivec_allocate(), array_get_index(), ivec_put(), svec_print()
 @endif
 */
void array_print(array *x, char *name, char format, int digits)
{
  int i,k,*I=NULL;
  if(array_is_empty(x)){
    if(name!=NULL){ printf("%s=NULL\n",name); }else{ printf("NULL\n"); }
    return;
  }
  if(!(format=='f' || format=='e' || format=='g')){ format='g'; }
  if(digits<0){ digits=6; }
  if(ARRAY_TYPE(x)=='a'){
    I=ivec_allocate(ARRAY_NDIM(x));
    for(k=0; k<ARRAY_SIZE(x); k++){
      array_get_index(I,x,k);
      if(name!=NULL){ printf("%s",name); }
      for(i=0; i<ARRAY_NDIM(x); i++){ printf("[%d]",I[i]); }
      if(ARRAY_AVEC(x,k)==NULL){
        printf("=NULL\n");
      }else{
        printf("=array('%c',%d,[",ARRAY_TYPE(ARRAY_AVEC(x,k)),ARRAY_NDIM(ARRAY_AVEC(x,k)));
        ivec_put(ARRAY_NDIM(ARRAY_AVEC(x,k)),ARRAY_DIM_P(ARRAY_AVEC(x,k)),",");
        printf("])\n");
      }
    }
  }else{
    if(ARRAY_NDIM(x)==1){
      if(name!=NULL){ printf("%s=\n",name); }
      if(ARRAY_TYPE(x)=='s'){  svec_print(ARRAY_SIZE(x),&ARRAY_SVEC(x,0),NULL); }
      if(ARRAY_TYPE(x)=='i'){  ivec_print(ARRAY_SIZE(x),&ARRAY_IVEC(x,0),NULL); }
      if(ARRAY_TYPE(x)=='d'){  dvec_print(ARRAY_SIZE(x),&ARRAY_DVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='z'){  zvec_print(ARRAY_SIZE(x),&ARRAY_ZVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='r'){  rvec_print(ARRAY_SIZE(x),&ARRAY_RVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='c'){  cvec_print(ARRAY_SIZE(x),&ARRAY_CVEC(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='R'){ irvec_print(ARRAY_SIZE(x),&ARRAY_RVEC0(x,0),&ARRAY_RVEC1(x,0),NULL,format,digits); }
      if(ARRAY_TYPE(x)=='C'){ icvec_print(ARRAY_SIZE(x),&ARRAY_CVEC0(x,0),&ARRAY_CVEC1(x,0),NULL,format,digits); }
    }else{
      I=ivec_allocate(ARRAY_NDIM(x));
      for(k=0; k<ARRAY_SIZE(x); k+=ARRAY_LD1(x)){
        array_get_index(I,x,k);
        printf("%s%s",(name==NULL?"":name),(ARRAY_NDIM(x)==2?"":"[][]"));
        for(i=2; i<ARRAY_NDIM(x); i++){ printf("[%d]",I[i]); }
        printf("=\n");
        if(ARRAY_TYPE(x)=='s'){  smat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_S(x)+k,ARRAY_LD0(x),NULL); }
        if(ARRAY_TYPE(x)=='i'){  imat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_I(x)+k,ARRAY_LD0(x),NULL); }
        if(ARRAY_TYPE(x)=='d'){  dmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_D(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='z'){  zmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_Z(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='r'){  rmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='c'){  cmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='R'){ irmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_R(x)+k,ARRAY_LD0(x),ARRAY_P1_R(x)+k,ARRAY_LD0(x),NULL,format,digits); }
        if(ARRAY_TYPE(x)=='C'){ icmat_print(ARRAY_M(x),ARRAY_N(x),ARRAY_P0_C(x)+k,ARRAY_LD0(x),ARRAY_P1_C(x)+k,ARRAY_LD0(x),NULL,format,digits); }
      }
      I=ivec_free(I);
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
 @details Inputs remain caller-owned. Use valid shapes and indices. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 array_get_index(index, x, t);
 @endcode
 @see array.c
 @else
 @brief 一次元の位置を 0 始まりの多次元添字に変換。
 @param[out] index 各軸に整数一つ。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] t 範囲内の一次元添字。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 array_get_index(index, x, t);
 @endcode
 @see array.c
 @endif
 */
void array_get_index(int *index, array *x, int t)
{
  int i;
  NULL_EXC1(x);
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
 @return Linear position or −1 for NULL x.
 @details Inputs remain caller-owned. Use valid shapes and indices.
 @code{.c}
 int result = array_get_position(index, x);
 @endcode
 @see array.c
 @else
 @brief index[0] に i ≥ 1 の index[i] と LD[i−1] の積の総和を加算。
 @param[in] index 有効な 0 始まりの添字。
 @param[in] x 呼出側所有の入力配列 x。
 @return 一次元添字。x が NULL なら −1。
 @details 入力は呼出側所有。有効な形状と添字を用いる。
 @code{.c}
 int result = array_get_position(index, x);
 @endcode
 @see array.c
 @endif
 */
int array_get_position(int *index, array *x)
{
  int i,k=0;
  if(x==NULL){ return -1; }
  k=index[0];
  for(i=1; i<ARRAY_NDIM(x); i++){
    k=k+index[i]*ARRAY_LD(x,i-1);
  }
  return k;
}

/** @} */

///////////////////////////////////////////////

/** @name array型のキャストに関する関数 */
/** @{ */

/**
 @if en
 @brief Convert the array to the selected type.
 @param[in] type Array type code.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get(type, x);
 @endcode
 @see array_allocate(), dvec_set_dvec(), dvec_set_zvec(), dvec_set_rvec(), dvec_set_cvec()
 @else
 @brief 指定した型の配列に変換。
 @param[in] type 配列の型記号。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get(type, x);
 @endcode
 @see array_allocate(), dvec_set_dvec(), dvec_set_zvec(), dvec_set_rvec(), dvec_set_cvec()
 @endif
 */
array *array_get(int type, array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(type=='d'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='z'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='r'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='c'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='R'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_dvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_zvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  if(type=='C'){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_dvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_zvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  }
  return y;
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] x Borrowed input array x.
 @param[in] format Format string.
 @param[in] digits Digit count.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_char(x, format, digits);
 @endcode
 @see array_allocate(), svec_copy(), ivec_get_s(), dvec_get_svec(), zvec_get_svec()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] format 書式文字列。
 @param[in] digits 桁数。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_char(x, format, digits);
 @endcode
 @see array_allocate(), svec_copy(), ivec_get_s(), dvec_get_svec(), zvec_get_svec()
 @endif
 */
array *array_get_char(array *x, char format, int digits)
{
  array *y=NULL;
  if(!(format=='f' || format=='e' || format=='g')){ format='g'; }
  if(digits<0){ digits=6; }
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  svec_copy (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  ivec_get_s(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_D(x),format,digits); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_Z(x),format,digits); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_R(x),format,digits); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_C(x),format,digits); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_R(x),ARRAY_P1_R(x),format,digits); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_get_svec(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_C(x),ARRAY_P1_C(x),format,digits); }
  return y;
}

/**
 @if en
 @brief Convert entries to integers.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_int(x);
 @endcode
 @see array_allocate(), ivec_set_s(), ivec_copy(), dvec_get_ivec(), zvec_get_ivec()
 @else
 @brief 各要素を整数に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_int(x);
 @endcode
 @see array_allocate(), ivec_set_s(), ivec_copy(), dvec_get_ivec(), zvec_get_ivec()
 @endif
 */
array *array_get_int(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  ivec_set_s (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  ivec_copy  (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_get_ivec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to real form.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_real(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), dvec_real_zvec()
 @else
 @brief 実数形式に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_real(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), dvec_copy_dvec(), dvec_real_zvec()
 @endif
 */
array *array_get_real(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  svec_copy(ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  ivec_copy(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_real_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_real_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_real_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to complex form.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_complex(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), zvec_set_dvec(), zvec_copy_zvec()
 @else
 @brief 複素数形式に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_complex(x);
 @endcode
 @see array_allocate(), svec_copy(), ivec_copy(), zvec_set_dvec(), zvec_copy_zvec()
 @endif
 */
array *array_get_complex(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ y=array_allocate('s',ARRAY_NDIM(x),ARRAY_DIM_P(x));  svec_copy  (ARRAY_SIZE(y),ARRAY_P0_S(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i'){ y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));  ivec_copy  (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_set_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_copy_cvec  (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_copy_icvec  (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to double or double complex.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_double(x);
 @endcode
 @see svec_has(), array_allocate(), dvec_set_svec(), zvec_set_svec(), dvec_set_ivec()
 @else
 @brief 倍精度の実数または複素数に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_double(x);
 @endcode
 @see svec_has(), array_allocate(), dvec_set_svec(), zvec_set_svec(), dvec_set_ivec()
 @endif
 */
array *array_get_double(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=svec_has(ARRAY_SIZE(x),ARRAY_P0_S(x),"iIjJ"); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_set_ivec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_get_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_get_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_get_dvec (ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_get_zvec (ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to multiprecision point values.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_multi(x);
 @endcode
 @see svec_has(), array_allocate(), cvec_set_svec(), rvec_set_svec(), rvec_set_ivec()
 @else
 @brief 多倍長の点数値に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_multi(x);
 @endcode
 @see svec_has(), array_allocate(), cvec_set_svec(), rvec_set_svec(), rvec_set_ivec()
 @endif
 */
array *array_get_multi(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=svec_has(ARRAY_SIZE(x),ARRAY_P0_S(x),"iIjJ"); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_ivec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Convert to multiprecision intervals.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_imulti(x);
 @endcode
 @see svec_has(), array_allocate(), icvec_set_svec(), irvec_set_svec(), irvec_set_ivec()
 @else
 @brief 多倍長区間に変換。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_imulti(x);
 @endcode
 @see svec_has(), array_allocate(), icvec_set_svec(), irvec_set_svec(), irvec_set_ivec()
 @endif
 */
array *array_get_imulti(array *x)
{
  int flag=0;
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='s'){ flag=svec_has(ARRAY_SIZE(x),ARRAY_P0_S(x),"iIjJ"); }
  if(ARRAY_TYPE(x)=='s' &&  flag){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='s' && !flag){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_svec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_S(x)); }
  if(ARRAY_TYPE(x)=='i')         { y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_ivec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_I(x),ARRAY_P0_I(x)); }
  if(ARRAY_TYPE(x)=='d')         { y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z')         { y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r')         { y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c')         { y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R')         { y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C')         { y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Construct intervals from matching lower and upper arrays.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_imulti2(x0, x1);
 @endcode
 @see array_same_dim_check(), array_allocate(), irvec_set_dvec(), icvec_set_dvec_zvec(), icvec_set_zvec_dvec()
 @else
 @brief 同じ形状の下端と上端から区間を構成。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_imulti2(x0, x1);
 @endcode
 @see array_same_dim_check(), array_allocate(), irvec_set_dvec(), icvec_set_dvec_zvec(), icvec_set_zvec_dvec()
 @endif
 */
array *array_get_imulti2(array *x0, array *x1)
{
  array *y=NULL;
  if(x0==NULL || x1==NULL){ return y; }
  if(!array_same_dim_check(x0,x1)){ return y; }
  if(ARRAY_TYPE(x0)=='d' && ARRAY_TYPE(x1)=='d'){ y=array_allocate('R',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); irvec_set_dvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x0),ARRAY_P0_D(x1)); }
  if(ARRAY_TYPE(x0)=='d' && ARRAY_TYPE(x1)=='z'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_dvec_zvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x0),ARRAY_P0_Z(x1)); }
  if(ARRAY_TYPE(x0)=='z' && ARRAY_TYPE(x1)=='d'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_zvec_dvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x0),ARRAY_P0_D(x1)); }
  if(ARRAY_TYPE(x0)=='z' && ARRAY_TYPE(x1)=='z'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_zvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x0),ARRAY_P0_Z(x1)); }
  if(ARRAY_TYPE(x0)=='r' && ARRAY_TYPE(x1)=='r'){ y=array_allocate('R',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); irvec_set_rvec (ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x0),ARRAY_P0_R(x1)); }
  if(ARRAY_TYPE(x0)=='r' && ARRAY_TYPE(x1)=='c'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_rvec_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x0),ARRAY_P0_C(x1)); }
  if(ARRAY_TYPE(x0)=='c' && ARRAY_TYPE(x1)=='r'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_cvec_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x0),ARRAY_P0_R(x1)); }
  if(ARRAY_TYPE(x0)=='c' && ARRAY_TYPE(x1)=='c'){ y=array_allocate('C',ARRAY_NDIM(x0),ARRAY_DIM_P(x0)); icvec_set_cvec (ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x0),ARRAY_P0_C(x1)); }
  return y;
}

/**
 @if en
 @brief Combine matching real and imaginary arrays.
 @param[in] xr Real components.
 @param[in] xi Imaginary components.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_complex2(xr, xi);
 @endcode
 @see array_same_dim_check(), array_allocate(), zvec_set_dvec_dvec(), cvec_set_rvec_rvec(), icvec_set_rvec_rvec()
 @else
 @brief 同じ形状の実部と虚部を合成。
 @param[in] xr 実部。
 @param[in] xi 虚部。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_complex2(xr, xi);
 @endcode
 @see array_same_dim_check(), array_allocate(), zvec_set_dvec_dvec(), cvec_set_rvec_rvec(), icvec_set_rvec_rvec()
 @endif
 */
array *array_get_complex2(array *xr, array *xi)
{
  array *y=NULL;
  if(xr==NULL || xi==NULL){ return y; }
  if(!array_same_dim_check(xr,xi)){ return y; }
  if(ARRAY_TYPE(xr)=='d' && ARRAY_TYPE(xi)=='d'){ y=array_allocate('z',ARRAY_NDIM(xr),ARRAY_DIM_P(xr));  zvec_set_dvec_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(xr),ARRAY_P0_D(xi)); }
  if(ARRAY_TYPE(xr)=='r' && ARRAY_TYPE(xi)=='r'){ y=array_allocate('c',ARRAY_NDIM(xr),ARRAY_DIM_P(xr));  cvec_set_rvec_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(xr),ARRAY_P0_R(xi)); }
  if(ARRAY_TYPE(xr)=='R' && ARRAY_TYPE(xi)=='R'){ y=array_allocate('C',ARRAY_NDIM(xr),ARRAY_DIM_P(xr)); icvec_set_rvec_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(xr),ARRAY_P0_R(xi),ARRAY_P1_R(xr),ARRAY_P1_R(xi)); }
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
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_prec(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), ivec_set_all(), rvec_get_prec(), cvec_get_prec()
 @else
 @brief 各要素の精度をビット単位で取得。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_prec(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), ivec_set_all(), rvec_get_prec(), cvec_get_prec()
 @endif
 */
array *array_get_prec(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='d'){ ivec_set_all  (ARRAY_SIZE(y),ARRAY_P0_I(y),53); }
  if(ARRAY_TYPE(x)=='z'){ ivec_set_all  (ARRAY_SIZE(y),ARRAY_P0_I(y),53); }
  if(ARRAY_TYPE(x)=='r'){ rvec_get_prec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ cvec_get_prec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ irvec_get_prec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ icvec_get_prec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Collect signs through the type-specific sign routine.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_get_sign(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), rvec_get_sgn(), cvec_get_sgn(), irvec_get_sgn()
 @else
 @brief 型別の関数で各要素の符号を取得。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_get_sign(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), rvec_get_sgn(), cvec_get_sgn(), irvec_get_sgn()
 @endif
 */
array *array_get_sign(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='r'){ rvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ cvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ irvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ icvec_get_sgn(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Collect exponents through the type-specific routine.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note For real intervals, irget_exp uses the binary exponent of the midpoint.
 @code{.c}
 array * result = array_get_exp(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), dvec_get_exp(), zvec_get_exp(), rvec_get_exp()
 @else
 @brief 型別の関数で各要素の指数を取得。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 実区間では irget_exp が中点の二進指数を返す。
 @code{.c}
 array * result = array_get_exp(x);
 @endcode
 @see array_allocate(), ivec_set_zeros(), dvec_get_exp(), zvec_get_exp(), rvec_get_exp()
 @endif
 */
array *array_get_exp(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  ivec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_I(y));
  if(ARRAY_TYPE(x)=='d'){ dvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ zvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ rvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ cvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ irvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ icvec_get_exp(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build a NaN mask.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_isnan(x);
 @endcode
 @see array_allocate(), isnan_dvec(), isnan_zvec(), isnan_rvec(), isnan_cvec()
 @else
 @brief NaN の判定配列を作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_isnan(x);
 @endcode
 @see array_allocate(), isnan_dvec(), isnan_zvec(), isnan_rvec(), isnan_cvec()
 @endif
 */
array *array_isnan(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='d'){ isnan_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ isnan_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ isnan_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ isnan_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ isnan_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ isnan_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build an infinity mask.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_isinf(x);
 @endcode
 @see array_allocate(), isinf_dvec(), isinf_zvec(), isinf_rvec(), isinf_cvec()
 @else
 @brief 無限大の判定配列を作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_isinf(x);
 @endcode
 @see array_allocate(), isinf_dvec(), isinf_zvec(), isinf_rvec(), isinf_cvec()
 @endif
 */
array *array_isinf(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='d'){ isinf_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ isinf_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ isinf_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ isinf_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ isinf_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ isinf_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Build a finiteness mask.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_isfinite(x);
 @endcode
 @see array_allocate(), isfinite_dvec(), isfinite_zvec(), isfinite_rvec(), isfinite_cvec()
 @else
 @brief 有限値の判定配列を作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_isfinite(x);
 @endcode
 @see array_allocate(), isfinite_dvec(), isfinite_zvec(), isfinite_rvec(), isfinite_cvec()
 @endif
 */
array *array_isfinite(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  y=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  if(ARRAY_TYPE(x)=='d'){ isfinite_dvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ isfinite_zvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ isfinite_rvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ isfinite_cvec (ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ isfinite_irvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ isfinite_icvec(ARRAY_SIZE(y),ARRAY_P0_I(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `-x`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_neg(x);
 @endcode
 @see array_allocate(), dvec_neg_dvec(), zvec_neg_zvec(), rvec_neg_rvec(), cvec_neg_cvec()
 @else
 @brief 要素別の `-x`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_neg(x);
 @endcode
 @see array_allocate(), dvec_neg_dvec(), zvec_neg_zvec(), rvec_neg_rvec(), cvec_neg_cvec()
 @endif
 */
array *array_neg(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_neg_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),             ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_neg_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),             ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_neg_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),             ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_neg_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),             ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_neg_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_neg_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `floor(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_floor(x);
 @endcode
 @see array_allocate(), dvec_intfloor_dvec(), zvec_intfloor_zvec(), rvec_intfloor_rvec(), cvec_intfloor_cvec()
 @else
 @brief 要素別の `floor(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_floor(x);
 @endcode
 @see array_allocate(), dvec_intfloor_dvec(), zvec_intfloor_zvec(), rvec_intfloor_rvec(), cvec_intfloor_cvec()
 @endif
 */
array *array_floor(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_intfloor_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_intfloor_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_intfloor_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_intfloor_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_intfloor_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_intfloor_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `ceil(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_ceil(x);
 @endcode
 @see array_allocate(), dvec_intceil_dvec(), zvec_intceil_zvec(), rvec_intceil_rvec(), cvec_intceil_cvec()
 @else
 @brief 要素別の `ceil(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_ceil(x);
 @endcode
 @see array_allocate(), dvec_intceil_dvec(), zvec_intceil_zvec(), rvec_intceil_rvec(), cvec_intceil_cvec()
 @endif
 */
array *array_ceil(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_intceil_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_intceil_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_intceil_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_intceil_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_intceil_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_intceil_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `round(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_round(x);
 @endcode
 @see array_allocate(), dvec_intround_dvec(), zvec_intround_zvec(), rvec_intround_rvec(), cvec_intround_cvec()
 @else
 @brief 要素別の `round(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_round(x);
 @endcode
 @see array_allocate(), dvec_intround_dvec(), zvec_intround_zvec(), rvec_intround_rvec(), cvec_intround_cvec()
 @endif
 */
array *array_round(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_intround_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_intround_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_intround_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_intround_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_intround_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_intround_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `trunc(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_trunc(x);
 @endcode
 @see array_allocate(), dvec_inttrunc_dvec(), zvec_inttrunc_zvec(), rvec_inttrunc_rvec(), cvec_inttrunc_cvec()
 @else
 @brief 要素別の `trunc(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_trunc(x);
 @endcode
 @see array_allocate(), dvec_inttrunc_dvec(), zvec_inttrunc_zvec(), rvec_inttrunc_rvec(), cvec_inttrunc_cvec()
 @endif
 */
array *array_trunc(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_inttrunc_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_inttrunc_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_inttrunc_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_inttrunc_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_inttrunc_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_inttrunc_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `trunc2(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_trunc2(x, y);
 @endcode
 @see array_is_scalar(), array_allocate(), rvec_trunc2_rvec(), cvec_trunc2_cvec(), irvec_trunc2_irvec()
 @else
 @brief 要素別の `trunc2(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_trunc2(x, y);
 @endcode
 @see array_is_scalar(), array_allocate(), rvec_trunc2_rvec(), cvec_trunc2_cvec(), irvec_trunc2_irvec()
 @endif
 */
array *array_trunc2(array *x, array *y)
{
  array *z=NULL;
  if(ARRAY_TYPE(y)=='d' && array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_trunc2_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_trunc2_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_trunc2_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_trunc2_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0]); }
  }else if(ARRAY_TYPE(y)=='d' && array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_trunc2_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_trunc2_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_trunc2_irvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_trunc2_icvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)); }
    }
  return z;
}

/**
 @if en
 @brief Elementwise `trunc10(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_trunc10(x, y);
 @endcode
 @see array_is_scalar(), array_allocate(), rvec_trunc10_rvec(), cvec_trunc10_cvec(), irvec_trunc10_irvec()
 @else
 @brief 要素別の `trunc10(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_trunc10(x, y);
 @endcode
 @see array_is_scalar(), array_allocate(), rvec_trunc10_rvec(), cvec_trunc10_cvec(), irvec_trunc10_irvec()
 @endif
 */
array *array_trunc10(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(ARRAY_TYPE(y)=='d' && array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_trunc10_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_trunc10_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_trunc10_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_trunc10_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0]); }
  }else if(ARRAY_TYPE(y)=='d' && array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_trunc10_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_trunc10_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_trunc10_irvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_trunc10_icvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)); }
  }
  return z;
}

/**
 @if en
 @brief Extract lower bounds.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti0(x);
 @endcode
 @see array_allocate(), rvec_copy_rvec(), cvec_copy_cvec()
 @else
 @brief 下端を抽出。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti0(x);
 @endcode
 @see array_allocate(), rvec_copy_rvec(), cvec_copy_cvec()
 @endif
 */
array *array_imulti0(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  return y;
}

/**
 @if en
 @brief Extract upper bounds.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti1(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_copy_zvec(), rvec_copy_rvec(), cvec_copy_cvec()
 @else
 @brief 上端を抽出。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti1(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_copy_zvec(), rvec_copy_rvec(), cvec_copy_cvec()
 @endif
 */
array *array_imulti1(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Compute interval radii.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti_rad(x);
 @endcode
 @see array_allocate(), dvec_set_zeros(), zvec_set_zeros(), rvec_set_zeros(), cvec_set_zeros()
 @else
 @brief 区間の半径を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti_rad(x);
 @endcode
 @see array_allocate(), dvec_set_zeros(), zvec_set_zeros(), rvec_set_zeros(), cvec_set_zeros()
 @endif
 */
array *array_imulti_rad(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_D(y)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_Z(y)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_C(y)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_rad_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_rad_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Compute interval midpoints.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti_mid(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_copy_zvec(), rvec_copy_rvec(), cvec_copy_cvec()
 @else
 @brief 区間の中点を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti_mid(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_copy_zvec(), rvec_copy_rvec(), cvec_copy_cvec()
 @endif
 */
array *array_imulti_mid(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_copy_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_copy_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_mid_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_mid_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Upper bound on the magnitude.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti_mag(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @else
 @brief 絶対値の上限。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti_mag(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @endif
 */
array *array_imulti_mag(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_mag_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_mag_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Lower bound on the magnitude.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imulti_mig(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @else
 @brief 絶対値の下限。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imulti_mig(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @endif
 */
array *array_imulti_mig(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_mig_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_mig_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Extract the real part.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_real(x);
 @endcode
 @see array.c
 @else
 @brief 実部を抽出。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_real(x);
 @endcode
 @see array.c
 @endif
 */
array *array_real(array *x)
{
  return array_get_real(x);
}

/**
 @if en
 @brief Extract the imaginary part.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_imag(x);
 @endcode
 @see array_allocate(), dvec_set_zeros(), dvec_imag_zvec(), rvec_set_zeros(), rvec_imag_cvec()
 @else
 @brief 虚部を抽出。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_imag(x);
 @endcode
 @see array_allocate(), dvec_set_zeros(), dvec_imag_zvec(), rvec_set_zeros(), rvec_imag_cvec()
 @endif
 */
array *array_imag(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_D(y)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_imag_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_imag_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_set_zeros(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_imag_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `conj(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_conj(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_conj_zvec(), rvec_copy_rvec(), cvec_conj_cvec()
 @else
 @brief 要素別の `conj(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_conj(x);
 @endcode
 @see array_allocate(), dvec_copy_dvec(), zvec_conj_zvec(), rvec_copy_rvec(), cvec_conj_cvec()
 @endif
 */
array *array_conj(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_copy_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_conj_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),              ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_copy_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_conj_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),              ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_copy_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_conj_icvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `|x|`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_abs(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @else
 @brief 要素別の `|x|`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_abs(x);
 @endcode
 @see array_allocate(), dvec_abs_dvec(), dvec_abs_zvec(), rvec_abs_rvec(), rvec_abs_cvec()
 @endif
 */
array *array_abs(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_abs_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_abs_zvec(ARRAY_SIZE(y),ARRAY_P0_D(y),              ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_abs_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_abs_cvec(ARRAY_SIZE(y),ARRAY_P0_R(y),              ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_abs_irvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_abs_icvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Reduce the array to its maximum.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_max(x);
 @endcode
 @see array_allocate_scalar(), dmax_dvec(), zmax_zvec(), rmax_rvec(), cmax_cvec()
 @else
 @brief 全要素の最大値を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_max(x);
 @endcode
 @see array_allocate_scalar(), dmax_dvec(), zmax_zvec(), rmax_rvec(), cmax_cvec()
 @endif
 */
array *array_max(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=dmax_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=zmax_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate_scalar('r'); rmax_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate_scalar('c'); cmax_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate_scalar('R'); irmax_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate_scalar('C'); icmax_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Reduce the array to its minimum.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_min(x);
 @endcode
 @see array_allocate_scalar(), dmin_dvec(), zmin_zvec(), rmin_rvec(), cmin_cvec()
 @else
 @brief 全要素の最小値を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_min(x);
 @endcode
 @see array_allocate_scalar(), dmin_dvec(), zmin_zvec(), rmin_rvec(), cmin_cvec()
 @endif
 */
array *array_min(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=dmin_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=zmin_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate_scalar('r'); rmin_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate_scalar('c'); cmin_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate_scalar('R'); irmin_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate_scalar('C'); icmin_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Sum all entries into a scalar.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_sum(x);
 @endcode
 @see array_allocate_scalar(), dsum_dvec(), zsum_zvec(), rsum_rvec(), csum_cvec()
 @else
 @brief 全要素を合計してスカラーを作成。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_sum(x);
 @endcode
 @see array_allocate_scalar(), dsum_dvec(), zsum_zvec(), rsum_rvec(), csum_cvec()
 @endif
 */
array *array_sum(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate_scalar('d'); ARRAY_P0_D(y)[0]=dsum_dvec(ARRAY_SIZE(x),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate_scalar('z'); ARRAY_P0_Z(y)[0]=zsum_zvec(ARRAY_SIZE(x),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate_scalar('r'); rsum_rvec(ARRAY_P0_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate_scalar('c'); csum_cvec(ARRAY_P0_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x)); }
  if(ARRAY_TYPE(x)=='R'){ y=array_allocate_scalar('R'); irsum_irvec(ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0],ARRAY_SIZE(x),ARRAY_P0_R(x),ARRAY_P1_R(x)); }
  if(ARRAY_TYPE(x)=='C'){ y=array_allocate_scalar('C'); icsum_icvec(ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0],ARRAY_SIZE(x),ARRAY_P0_C(x),ARRAY_P1_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `max2(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_max2(x, y);
 @endcode
 @see array_same_dim_check(), array_allocate(), rvec_max2_rvec_rvec(), cvec_max2_cvec_cvec(), irvec_max2_irvec_irvec()
 @else
 @brief 要素別の `max2(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_max2(x, y);
 @endcode
 @see array_same_dim_check(), array_allocate(), rvec_max2_rvec_rvec(), cvec_max2_cvec_cvec(), irvec_max2_irvec_irvec()
 @endif
 */
array *array_max2(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_max2_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_max2_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_max2_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_max2_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }else if(array_is_scalar(x)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); rvec_max2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); cvec_max2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(y),ARRAY_DIM_P(y)); irvec_max2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(y),ARRAY_DIM_P(y)); icvec_max2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }else if(array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_max2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_max2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_max2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_max2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `min2(x,y)`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_min2(x, y);
 @endcode
 @see array_same_dim_check(), array_allocate(), rvec_min2_rvec_rvec(), cvec_min2_cvec_cvec(), irvec_min2_irvec_irvec()
 @else
 @brief 要素別の `min2(x,y)`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_min2(x, y);
 @endcode
 @see array_same_dim_check(), array_allocate(), rvec_min2_rvec_rvec(), cvec_min2_cvec_cvec(), irvec_min2_irvec_irvec()
 @endif
 */
array *array_min2(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  if(array_same_dim_check(x,y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_min2_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_min2_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_min2_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_min2_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }else if(array_is_scalar(x)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); rvec_min2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); cvec_min2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(y),ARRAY_DIM_P(y)); irvec_min2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(y),ARRAY_DIM_P(y)); icvec_min2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }else if(array_is_scalar(y)){
    if(ARRAY_TYPE(x)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_min2_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_min2_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R'){ z=array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)); irvec_min2_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C'){ z=array_allocate('C',ARRAY_NDIM(x),ARRAY_DIM_P(x)); icvec_min2_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `exp(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_exp(x);
 @endcode
 @see array_allocate(), dvec_exp_dvec(), zvec_exp_zvec(), rvec_exp_rvec(), cvec_exp_cvec()
 @else
 @brief 要素別の `exp(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_exp(x);
 @endcode
 @see array_allocate(), dvec_exp_dvec(), zvec_exp_zvec(), rvec_exp_rvec(), cvec_exp_cvec()
 @endif
 */
array *array_exp(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x));  dvec_exp_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
  if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x));  zvec_exp_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
  if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));  rvec_exp_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
  if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));  cvec_exp_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  return y;
}

/**
 @if en
 @brief Elementwise `sqrt(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_sqrt(x);
 @endcode
 @see array_allocate(), dvec_sqrt_dvec(), zvec_sqrt_zvec(), rvec_sqrt_rvec(), cvec_sqrt_cvec()
 @else
 @brief 要素別の `sqrt(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_sqrt(x);
 @endcode
 @see array_allocate(), dvec_sqrt_dvec(), zvec_sqrt_zvec(), rvec_sqrt_rvec(), cvec_sqrt_cvec()
 @endif
 */
array *array_sqrt(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_sqrt_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x));  }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_sqrt_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x));  }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_sqrt_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x));  }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_sqrt_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x));  }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(y)=='d' && dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=array_free(y); y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_sqrt_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(y)=='r' && rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=array_free(y); y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_sqrt_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_log(x);
 @endcode
 @see array_allocate(), dvec_log_dvec(), zvec_log_zvec(), rvec_log_rvec(), cvec_log_cvec()
 @else
 @brief 要素別の `log(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_log(x);
 @endcode
 @see array_allocate(), dvec_log_dvec(), zvec_log_zvec(), rvec_log_rvec(), cvec_log_cvec()
 @endif
 */
array *array_log(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_log_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_log_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=array_free(y); y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=array_free(y); y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log2(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_log2(x);
 @endcode
 @see array_allocate(), dvec_log2_dvec(), zvec_log2_zvec(), rvec_log2_rvec(), cvec_log2_cvec()
 @else
 @brief 要素別の `log2(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_log2(x);
 @endcode
 @see array_allocate(), dvec_log2_dvec(), zvec_log2_zvec(), rvec_log2_rvec(), cvec_log2_cvec()
 @endif
 */
array *array_log2(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_log2_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log2_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_log2_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log2_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=array_free(y); y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log2_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=array_free(y); y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log2_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Elementwise `log10(x)`.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_log10(x);
 @endcode
 @see array_allocate(), dvec_log10_dvec(), zvec_log10_zvec(), rvec_log10_rvec(), cvec_log10_cvec()
 @else
 @brief 要素別の `log10(x)`。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_log10(x);
 @endcode
 @see array_allocate(), dvec_log10_dvec(), zvec_log10_zvec(), rvec_log10_rvec(), cvec_log10_cvec()
 @endif
 */
array *array_log10(array *x)
{
  array *y=NULL;
  if(x==NULL){ return y; }
  if(y==NULL){
    if(ARRAY_TYPE(x)=='d'){ y=array_allocate('d',ARRAY_NDIM(x),ARRAY_DIM_P(x)); dvec_log10_dvec(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='z'){ y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log10_zvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_Z(x)); }
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_log10_rvec(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log10_cvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_C(x)); }
  }
  if(y!=NULL){
    if(ARRAY_TYPE(x)=='d' && dvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_D(y),ARRAY_P0_D(x))){ y=array_free(y); y=array_allocate('z',ARRAY_NDIM(x),ARRAY_DIM_P(x)); zvec_log10_dvec(ARRAY_SIZE(y),ARRAY_P0_Z(y),ARRAY_P0_D(x)); }
    if(ARRAY_TYPE(x)=='r' && rvec_has_nan_finite(ARRAY_SIZE(y),ARRAY_P0_R(y),ARRAY_P0_R(x))){ y=array_free(y); y=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_log10_rvec(ARRAY_SIZE(y),ARRAY_P0_C(y),ARRAY_P0_R(x)); }
  }
  return y;
}

/**
 @if en
 @brief Invert a square matrix.
 @param[in] x Borrowed input array x.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_inv(x);
 @endcode
 @see array_is_matrix(), array_allocate(), rmat_inv_rmat(), cmat_inv_cmat(), irmat_inv_irmat()
 @else
 @brief 正方行列の逆行列を計算。
 @param[in] x 呼出側所有の入力配列 x。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_inv(x);
 @endcode
 @see array_is_matrix(), array_allocate(), rmat_inv_rmat(), cmat_inv_cmat(), irmat_inv_irmat()
 @endif
 */
array *array_inv(array *x)
{
  int dim[]={1,1};
  array *y=NULL;
  if(x==NULL){ return y; }
  // 行列が正方行列の場合のみ
  dim[0]=ARRAY_M(x);
  dim[1]=ARRAY_N(x);
  if(y==NULL && array_is_matrix(x) && dim[0]==dim[1]){
    if(ARRAY_TYPE(x)=='r'){ y=array_allocate('r',2,dim); rmat_inv_rmat(dim[0],ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='c'){ y=array_allocate('c',2,dim); cmat_inv_cmat(dim[0],ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='R'){ y=array_allocate('R',2,dim); irmat_inv_irmat(dim[0],ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_LD0(y),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_LD0(x)); }
    if(ARRAY_TYPE(x)=='C'){ y=array_allocate('C',2,dim); icmat_inv_icmat(dim[0],ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_LD0(y),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_LD0(x)); }
  }
  return y;
}

/**
 @if en
 @brief Compute eigenvalues of a square matrix A.
 @param[in] A Square coefficient matrix.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_eig(A);
 @endcode
 @see array_is_matrix(), array_allocate(), reig_hqr(), ceig_hqr(), cvec_is_real()
 @else
 @brief 正方行列 A の固有値を計算。
 @param[in] A 正方行列。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_eig(A);
 @endcode
 @see array_is_matrix(), array_allocate(), reig_hqr(), ceig_hqr(), cvec_is_real()
 @endif
 */
array *array_eig(array *A)
{
  int ndim=2,dim[]={1,1};
  array *lambda=NULL,*tmp=NULL;
  if(A==NULL){ return lambda; }
  // 行列が正方行列の場合のみ
  if(array_is_matrix(A) && ARRAY_M(A)>0 && ARRAY_M(A)==ARRAY_N(A) &&
     (ARRAY_TYPE(A)=='r' || ARRAY_TYPE(A)=='c')){
    dim[0]=ARRAY_M(A);
    lambda=array_allocate('c',ndim,dim);
    if(ARRAY_TYPE(A)=='r'){ reig_hqr(ARRAY_M(A),ARRAY_P0_C(lambda),ARRAY_P0_R(A),ARRAY_LD0(A),0); }
    if(ARRAY_TYPE(A)=='c'){ ceig_hqr(ARRAY_M(A),ARRAY_P0_C(lambda),ARRAY_P0_C(A),ARRAY_LD0(A),0); }
    if(ARRAY_TYPE(lambda)=='c' && cvec_is_real(ARRAY_M(A),ARRAY_P0_C(lambda))){
      tmp=array_real(lambda);
      lambda=array_free(lambda);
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
 @param[in] A Square coefficient matrix.
 @param[in] B Right-hand side.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @warning A nonzero solver status sets the result to NaN.
 @code{.c}
 array * result = array_lsolve(A, B);
 @endcode
 @see array_allocate(), rmat_lsolve_rmat_rmat(), cmat_lsolve_cmat_cmat(), cmat_lsolve_cmat_rmat(), cmat_lsolve_rmat_cmat()
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] A 正方行列。
 @param[in] B 右辺。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @warning 求解時の状態値が非ゼロなら結果を NaN にする。
 @code{.c}
 array * result = array_lsolve(A, B);
 @endcode
 @see array_allocate(), rmat_lsolve_rmat_rmat(), cmat_lsolve_cmat_cmat(), cmat_lsolve_cmat_rmat(), cmat_lsolve_rmat_cmat()
 @endif
 */
array *array_lsolve(array *A, array *B)
{
  int info=0,m,n,dim[]={1,1};
  array *X=NULL;
  if(ARRAY_M(A)==ARRAY_N(A) && ARRAY_M(A)==ARRAY_M(B)){
    n=ARRAY_M(A); m=ARRAY_N(B); dim[0]=n; dim[1]=m;
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='r'){ X=array_allocate('r',2,dim); info=rmat_lsolve_rmat_rmat(n,m,ARRAY_P0_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='c'){ X=array_allocate('c',2,dim); info=cmat_lsolve_cmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='r'){ X=array_allocate('c',2,dim); info=cmat_lsolve_cmat_rmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='c'){ X=array_allocate('c',2,dim); info=cmat_lsolve_rmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='R'){ X=array_allocate('R',2,dim); info=irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='R'){ X=array_allocate('R',2,dim); info=irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='r'){ X=array_allocate('R',2,dim); info=irmat_lsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='c'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='R'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='r'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='c'){ X=array_allocate('C',2,dim); info=icmat_lsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='R'){ X=array_allocate('C',2,dim); info=icmat_lsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
  }
  if(X!=NULL && info!=0){ array_set_nan(X); }
  return X;
}

/**
 @if en
 @brief Solve X A = B for square A.
 @param[in] A Square coefficient matrix.
 @param[in] B Right-hand side.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @warning A nonzero solver status sets the result to NaN.
 @code{.c}
 array * result = array_rsolve(A, B);
 @endcode
 @see array_allocate(), rmat_rsolve_rmat_rmat(), cmat_rsolve_cmat_cmat(), cmat_rsolve_cmat_rmat(), cmat_rsolve_rmat_cmat()
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] A 正方行列。
 @param[in] B 右辺。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @warning 求解時の状態値が非ゼロなら結果を NaN にする。
 @code{.c}
 array * result = array_rsolve(A, B);
 @endcode
 @see array_allocate(), rmat_rsolve_rmat_rmat(), cmat_rsolve_cmat_cmat(), cmat_rsolve_cmat_rmat(), cmat_rsolve_rmat_cmat()
 @endif
 */
array *array_rsolve(array *A, array *B)
{
  int info=0,m,n,dim[]={1,1};
  array *X=NULL;
  if(ARRAY_M(A)==ARRAY_N(A) && ARRAY_N(A)==ARRAY_N(B)){
    n=ARRAY_M(A); m=ARRAY_M(B); dim[0]=m; dim[1]=n;
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='r'){ X=array_allocate('r',2,dim); info=rmat_rsolve_rmat_rmat(n,m,ARRAY_P0_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='c'){ X=array_allocate('c',2,dim); info=cmat_rsolve_cmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='r'){ X=array_allocate('c',2,dim); info=cmat_rsolve_cmat_rmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='c'){ X=array_allocate('c',2,dim); info=cmat_rsolve_rmat_cmat(n,m,ARRAY_P0_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='R'){ X=array_allocate('R',2,dim); info=irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='R'){ X=array_allocate('R',2,dim); info=irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='r'){ X=array_allocate('R',2,dim); info=irmat_rsolve_irmat_irmat(n,m,ARRAY_P0_R(X),ARRAY_P1_R(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='c'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='R'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='C' && ARRAY_TYPE(B)=='r'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P1_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P0_R(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='r' && ARRAY_TYPE(B)=='C'){ X=array_allocate('C',2,dim); info=icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P0_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P1_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='R' && ARRAY_TYPE(B)=='c'){ X=array_allocate('C',2,dim); info=icmat_rsolve_irmat_icmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_R(A),ARRAY_P1_R(A),ARRAY_LD0(A),ARRAY_P0_C(B),ARRAY_P0_C(B),ARRAY_LD0(B)); }
    if(ARRAY_TYPE(A)=='c' && ARRAY_TYPE(B)=='R'){ X=array_allocate('C',2,dim); info=icmat_rsolve_icmat_irmat(n,m,ARRAY_P0_C(X),ARRAY_P1_C(X),ARRAY_LD0(X),ARRAY_P0_C(A),ARRAY_P0_C(A),ARRAY_LD0(A),ARRAY_P0_R(B),ARRAY_P1_R(B),ARRAY_LD0(B)); }
    if(X!=NULL && info!=0){ array_set_nan(X); }
  }
  return X;
}

/**
 @if en
 @brief Right division, solving Z y = x for a square divisor.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_mrdivide(x, y);
 @endcode
 @see array_is_scalar(), array_div(), array_is_matrix(), array_rsolve()
 @else
 @brief 右除算。正方の除数では Z y = x を解く。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_mrdivide(x, y);
 @endcode
 @see array_is_scalar(), array_div(), array_is_matrix(), array_rsolve()
 @endif
 */
array *array_mrdivide(array *x, array *y)
{
  array *z=NULL;
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){ z=array_div(x,y); }
  if(z==NULL && array_is_scalar(y))                      { z=array_div(x,y); }
  if(z==NULL && array_is_matrix(x) && array_is_matrix(y) && ARRAY_M(y)==ARRAY_N(y) && ARRAY_N(x)==ARRAY_N(y)){ z=array_rsolve(y,x); }
  return z;
}

/**
 @if en
 @brief Left division, solving x Z = y for a square divisor.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_mldivide(x, y);
 @endcode
 @see array_is_scalar(), array_div(), array_is_matrix(), array_lsolve()
 @else
 @brief 左除算。正方の除数では x Z = y を解く。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_mldivide(x, y);
 @endcode
 @see array_is_scalar(), array_div(), array_is_matrix(), array_lsolve()
 @endif
 */
array *array_mldivide(array *x, array *y)
{
  array *z=NULL;
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){ z=array_div(y,x); }
  if(z==NULL && array_is_scalar(x))                      { z=array_div(y,x); }
  if(z==NULL && array_is_matrix(x) && array_is_matrix(y) && ARRAY_M(x)==ARRAY_N(x) && ARRAY_M(x)==ARRAY_M(y)){ z=array_lsolve(x,y); }
  return z;
}

/**
 @if en
 @brief Matrix product x y or scalar multiplication.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_mmul(x, y);
 @endcode
 @see array_is_scalar(), array_mul(), array_is_matrix(), array_allocate(), rmat_mmul_rmat_rmat()
 @else
 @brief 行列積 x y またはスカラー倍。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_mmul(x, y);
 @endcode
 @see array_is_scalar(), array_mul(), array_is_matrix(), array_allocate(), rmat_mmul_rmat_rmat()
 @endif
 */
array *array_mmul(array *x, array *y)
{
  int mx,nx,my,ny,dim[]={1,1};
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){ z=array_mul(x,y); }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){ z=array_mul(x,y); }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){ z=array_mul(x,y); }
  // 行列の積が成立する場合
  mx=ARRAY_M(x);  nx=ARRAY_N(x);
  my=ARRAY_M(y);  ny=ARRAY_N(y);
  if(z==NULL && array_is_matrix(x) && array_is_matrix(y) && nx==my){
    dim[0]=mx; dim[1]=ny;
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=array_allocate('r',2,dim); rmat_mmul_rmat_rmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',2,dim); cmat_mmul_cmat_cmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=array_allocate('c',2,dim); cmat_mmul_cmat_rmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',2,dim); cmat_mmul_rmat_cmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ z=array_allocate('R',2,dim); irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ z=array_allocate('R',2,dim); irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ z=array_allocate('R',2,dim); irmat_mmul_irmat_irmat(mx,nx,ny,ARRAY_P0_R(z),ARRAY_LD0(z),ARRAY_P1_R(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ z=array_allocate('C',2,dim); icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P1_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P0_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ z=array_allocate('C',2,dim); icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P1_C(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ z=array_allocate('C',2,dim); icmat_mmul_icmat_irmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_C(x),ARRAY_LD0(x),ARRAY_P0_R(y),ARRAY_LD0(y),ARRAY_P1_R(y),ARRAY_LD0(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ z=array_allocate('C',2,dim); icmat_mmul_irmat_icmat(mx,nx,ny,ARRAY_P0_C(z),ARRAY_LD0(z),ARRAY_P1_C(z),ARRAY_LD0(z),ARRAY_P0_R(x),ARRAY_LD0(x),ARRAY_P1_R(x),ARRAY_LD0(x),ARRAY_P0_C(y),ARRAY_LD0(y),ARRAY_P0_C(y),ARRAY_LD0(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x + y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_add(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zadd_dz(), zadd_zd()
 @else
 @brief 要素別の `x + y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_add(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zadd_dz(), zadd_zd()
 @endif
 */
array *array_add(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)+ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zadd_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=zadd_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zadd_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  radd_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cadd_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  radd_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cadd_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  radd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cadd_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cadd_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cadd_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cadd_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cadd_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ iradd_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icadd_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ iradd_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icadd_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ iradd_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icadd_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icadd_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icadd_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icadd_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icadd_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icadd_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icadd_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_add_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_add_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_add_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_add_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_add_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_add_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_add_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_add_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_add_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_add_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_add_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_add_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_add_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_add_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_add_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_add_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_add_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_add_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_add_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_add_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_add_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_add_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_add_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_add_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_add_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_add_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_add_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_add_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_add_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_add_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_add_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_add_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_add_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_add_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_add_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_add_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_add_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_add_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_add_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_add_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_add_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_add_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_add_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_add_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_add_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_add_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_add_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_add_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_add_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_add_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_add_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_add_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_add_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_add_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_add_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_add_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_add_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_add_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_add_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_add_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_add_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_add_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_add_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_add_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_add_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_add_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_add_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_add_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_add_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x - y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_sub(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zsub_dz(), zsub_zd()
 @else
 @brief 要素別の `x - y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_sub(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zsub_dz(), zsub_zd()
 @endif
 */
array *array_sub(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの婆愛
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)-ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zsub_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=zsub_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zsub_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rsub_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  csub_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rsub_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  csub_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  csub_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  csub_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  csub_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  csub_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  csub_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  csub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  csub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irsub_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icsub_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irsub_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icsub_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irsub_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icsub_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icsub_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icsub_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icsub_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icsub_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icsub_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icsub_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_sub_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_sub_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_sub_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_sub_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_sub_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_sub_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_sub_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_sub_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_sub_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_sub_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_sub_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_sub_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_sub_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_sub_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_sub_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_sub_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_sub_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_sub_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_sub_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_sub_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_sub_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_sub_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_sub_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_sub_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_sub_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_sub_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_sub_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_sub_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_sub_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_sub_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_sub_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_sub_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_sub_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_sub_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_sub_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_sub_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_sub_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_sub_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_sub_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_sub_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_sub_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_sub_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_sub_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_sub_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_sub_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_sub_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_sub_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_sub_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_sub_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_sub_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_sub_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_sub_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_sub_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_sub_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_sub_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_sub_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_sub_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_sub_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_sub_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_sub_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_sub_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_sub_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_sub_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_sub_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_sub_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_sub_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_sub_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_sub_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_sub_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_sub_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_sub_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_sub_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_sub_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_sub_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_sub_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_sub_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_sub_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_sub_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_sub_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_sub_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_sub_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_sub_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_sub_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_sub_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x * y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_mul(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zmul_dz(), zmul_zd()
 @else
 @brief 要素別の `x * y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_mul(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zmul_dz(), zmul_zd()
 @endif
 */
array *array_mul(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 互換性のあるサイズの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)*ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zmul_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=zmul_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zmul_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rmul_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cmul_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rmul_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cmul_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cmul_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cmul_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cmul_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cmul_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cmul_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irmul_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icmul_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irmul_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icmul_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irmul_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icmul_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icmul_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icmul_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icmul_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icmul_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icmul_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icmul_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_mul_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_mul_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_mul_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_mul_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_mul_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_mul_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_mul_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_mul_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_mul_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_mul_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_mul_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_mul_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_mul_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_mul_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_mul_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_mul_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_mul_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_mul_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_mul_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_mul_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_mul_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_mul_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_mul_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_mul_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_mul_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_mul_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_mul_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_mul_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_mul_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_mul_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_mul_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_mul_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_mul_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_mul_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_mul_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_mul_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_mul_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_mul_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_mul_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_mul_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_mul_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_mul_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_mul_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_mul_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_mul_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_mul_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_mul_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_mul_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_mul_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_mul_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_mul_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_mul_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_mul_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_mul_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_mul_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_mul_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_mul_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_mul_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_mul_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_mul_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_mul_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_mul_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_mul_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_mul_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_mul_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_mul_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_mul_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_mul_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_mul_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_mul_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_mul_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_mul_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_mul_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_mul_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_mul_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_mul_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_mul_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_mul_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_mul_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_mul_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_mul_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_mul_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_mul_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_mul_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x / y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_div(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zdiv_dz(), zdiv_zd()
 @else
 @brief 要素別の `x / y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_div(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), array_get_inclusion_type(), zdiv_dz(), zdiv_zd()
 @endif
 */
array *array_div(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_DVEC0(z,0)=ARRAY_DVEC0(x,0)/ARRAY_DVEC0(y,0); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zdiv_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_ZVEC0(z,0)=zdiv_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_ZVEC0(z,0)=zdiv_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rdiv_dr(ARRAY_RVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cdiv_zr(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rdiv_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cdiv_rz(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cdiv_dc(ARRAY_CVEC0(z,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cdiv_zc(ARRAY_CVEC0(z,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cdiv_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cdiv_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cdiv_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irdiv_dr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icdiv_zr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irdiv_rd(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icdiv_rz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irdiv_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icdiv_dc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icdiv_zc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icdiv_rc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icdiv_cd(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icdiv_cz(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icdiv_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icdiv_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC1(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_div_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_div_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_div_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_div_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_div_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_div_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_div_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_div_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_div_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_div_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_div_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_div_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_div_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_div_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_div_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_div_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_div_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_div_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_div_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_div_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_div_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_div_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_div_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_div_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_div_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_div_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_div_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_div_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_div_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_div_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_div_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_div_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_div_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_div_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_div_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_div_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_div_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_div_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_div_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_div_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_div_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_div_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_div_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_div_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_div_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_div_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_div_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_div_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_div_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_div_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_div_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_div_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_div_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_div_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_div_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_div_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x))
  {
    z=array_allocate(array_get_inclusion_type(ARRAY_TYPE(x),ARRAY_TYPE(y)),ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){  dvec_div_dscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_D(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){  zvec_div_dscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_D(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){  zvec_div_zscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){  zvec_div_zscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_Z(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){  rvec_div_dscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){  cvec_div_zscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){  rvec_div_rscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){  cvec_div_rscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){  rvec_div_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){  cvec_div_dscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){  cvec_div_zscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){  cvec_div_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){  cvec_div_cscalar_dvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){  cvec_div_cscalar_zvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){  cvec_div_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){  cvec_div_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ irvec_div_idscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ icvec_div_izscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ irvec_div_irscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ icvec_div_irscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ irvec_div_irscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P1_R(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ icvec_div_idscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ icvec_div_izscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ icvec_div_irscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ icvec_div_icscalar_idvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ icvec_div_icscalar_izvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ icvec_div_icscalar_irvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ icvec_div_icscalar_icvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P1_C(z),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0],ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  return z;
}

/**
 @if en
 @brief Elementwise `x^y`.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @code{.c}
 array * result = array_pow(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), rpow_rr(), cpow_rc(), cpow_cr()
 @else
 @brief 要素別の `x^y`。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @code{.c}
 array * result = array_pow(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), rpow_rr(), cpow_rc(), cpow_cr()
 @endif
 */
array *array_pow(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方ともスカラーの場合
  if(z==NULL){
    if(array_is_scalar(x) && array_is_scalar(y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=array_allocate_scalar('r'); rpow_rr(ARRAY_RVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=array_allocate_scalar('c'); cpow_rc(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=array_allocate_scalar('c'); cpow_cr(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=array_allocate_scalar('c'); cpow_cc(ARRAY_CVEC0(z,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    }
    // サイズが同じ場合
    if(array_same_dim_check(x,y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_pow_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    }
    // yがスカラーの場合
    if(array_is_scalar(y)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)); rvec_pow_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x)); cvec_pow_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    }
    // xがスカラーの場合
    if(array_is_scalar(x)){
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ z=array_allocate('r',ARRAY_NDIM(y),ARRAY_DIM_P(y)); rvec_pow_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); cvec_pow_rscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_C(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); cvec_pow_cscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_R(y)); }
      if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y)); cvec_pow_cscalar_cvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_C(x)[0],ARRAY_P0_C(y)); }
    }
  }
  if(z!=NULL){
    // 両方ともスカラーの場合
    if(array_is_scalar(x) && array_is_scalar(y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && ris_nan(ARRAY_RVEC0(z,0)) && ris_finite(ARRAY_RVEC0(x,0)) && ris_finite(ARRAY_RVEC0(y,0))){
      z=array_free(z);
      z=array_allocate_scalar('c');
      cpow_rr(ARRAY_CVEC0(z,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0));
    }
    // サイズが同じ場合
    if(array_same_dim_check(x,y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && rvec_has_nan_finite_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x),ARRAY_P0_R(y))){
      z=array_free(z);
      z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));
      cvec_pow_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_R(y));
    }
    // yがスカラーの場合
    if(array_is_scalar(y) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && ris_finite(ARRAY_RVEC0(y,0)) && rvec_has_nan_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(x))){
      z=array_free(z);
      z=array_allocate('c',ARRAY_NDIM(x),ARRAY_DIM_P(x));
      cvec_pow_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]);
    }
    // xがスカラーの場合
    if(array_is_scalar(x) && ARRAY_TYPE(z)=='r' && ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r' && ris_finite(ARRAY_RVEC0(x,0)) && rvec_has_nan_finite(ARRAY_SIZE(z),ARRAY_P0_R(z),ARRAY_P0_R(y))){
      z=array_free(z);
      z=array_allocate('c',ARRAY_NDIM(y),ARRAY_DIM_P(y));
      cvec_pow_rscalar_rvec(ARRAY_SIZE(z),ARRAY_P0_C(z),ARRAY_P0_R(x)[0],ARRAY_P0_R(y));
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
 @brief Integer comparison mask for eq.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_eq(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), eq_dd(), eq_dz(), eq_zd()
 @else
 @brief 比較 eq の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_eq(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), eq_dd(), eq_dz(), eq_zd()
 @endif
 */
array *array_eq(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=eq_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=eq_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=eq_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=eq_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ eq_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ eq_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ eq_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ eq_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ eq_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ eq_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ eq_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ eq_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ eq_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ eq_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ eq_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ eq_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ eq_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ eq_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ eq_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ eq_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ eq_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ eq_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ eq_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ eq_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ eq_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ eq_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ eq_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ eq_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ eq_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ eq_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ eq_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ eq_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ eq_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ eq_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ eq_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ eq_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ eq_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ eq_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ eq_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ eq_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ eq_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ eq_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ eq_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ eq_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ eq_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ eq_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ eq_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ eq_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ eq_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ eq_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ eq_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ eq_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ eq_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ eq_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ eq_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ eq_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ eq_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ eq_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ eq_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ eq_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ eq_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ eq_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ eq_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ eq_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ eq_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ eq_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ eq_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ eq_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ eq_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ eq_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ eq_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ eq_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ eq_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ eq_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ eq_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ eq_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ eq_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ eq_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ eq_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ eq_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ eq_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ eq_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ eq_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ eq_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Integer comparison mask for ne.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_ne(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), ne_dd(), ne_dz(), ne_zd()
 @else
 @brief 比較 ne の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_ne(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), ne_dd(), ne_dz(), ne_zd()
 @endif
 */
array *array_ne(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ne_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ne_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ne_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ne_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ne_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ne_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ne_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ne_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ne_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ne_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ne_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ne_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ne_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ne_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ne_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ne_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ne_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ne_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ne_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ne_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ne_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ne_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ne_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ne_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ne_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ne_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ne_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ne_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ne_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ne_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ne_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ne_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ne_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ne_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ne_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ne_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ne_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ne_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ne_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ne_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ne_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ne_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ne_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ne_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ne_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ne_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ne_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ne_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ne_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ne_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ne_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ne_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ne_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ne_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ne_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ne_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ne_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ne_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ne_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ne_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ne_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ne_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ne_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ne_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ne_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ne_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ne_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ne_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ne_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ne_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ne_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ne_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ne_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ne_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ne_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ne_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ne_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ne_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ne_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ne_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ne_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ne_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ne_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ne_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Integer comparison mask for gt.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_gt(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), gt_dd(), gt_dz(), gt_zd()
 @else
 @brief 比較 gt の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_gt(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), gt_dd(), gt_dz(), gt_zd()
 @endif
 */
array *array_gt(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=gt_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=gt_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=gt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=gt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ gt_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ gt_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ gt_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ gt_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ gt_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ gt_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ gt_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ gt_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ gt_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ gt_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ gt_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ gt_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ gt_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ gt_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ gt_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ gt_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ gt_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ gt_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ gt_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ gt_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ gt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ gt_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ gt_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ gt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ gt_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ gt_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ gt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ gt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ gt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ gt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ gt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ gt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ gt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ gt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ gt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ gt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ gt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ gt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ gt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ gt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ gt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ gt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ gt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ gt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ gt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ gt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ gt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ gt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ gt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ gt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ gt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ gt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ lt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ lt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ lt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ lt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ lt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ lt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ lt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ lt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ lt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ lt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ lt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ lt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ lt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ lt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ lt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ lt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ lt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ lt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ lt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ lt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ lt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ lt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ lt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ lt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Integer comparison mask for ge.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_ge(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), ge_dd(), ge_dz(), ge_zd()
 @else
 @brief 比較 ge の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_ge(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), ge_dd(), ge_dz(), ge_zd()
 @endif
 */
array *array_ge(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=ge_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=ge_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=ge_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=ge_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ge_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ge_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ge_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ge_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ge_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ge_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ge_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ge_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ge_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ge_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ge_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ge_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ge_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ge_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ge_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ge_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ge_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ge_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ge_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ge_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ge_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ge_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ge_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ge_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ge_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ge_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ge_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ge_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ge_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ge_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ge_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ge_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ge_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ge_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ge_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ge_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ge_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ge_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ge_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ge_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ge_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ge_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ge_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ge_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ge_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ge_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ge_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ge_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ge_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ge_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ge_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ge_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ le_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ le_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ le_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ le_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ le_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ le_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ le_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ le_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ le_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ le_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ le_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ le_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ le_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ le_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ le_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ le_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ le_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ le_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ le_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ le_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ le_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ le_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ le_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ le_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}


/**
 @if en
 @brief Integer comparison mask for lt.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_lt(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), lt_dd(), lt_dz(), lt_zd()
 @else
 @brief 比較 lt の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_lt(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), lt_dd(), lt_dz(), lt_zd()
 @endif
 */
array *array_lt(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=lt_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=lt_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=lt_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=lt_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ lt_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ lt_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ lt_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ lt_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ lt_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ lt_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ lt_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ lt_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ lt_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ lt_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ lt_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ lt_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ lt_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ lt_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ lt_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ lt_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ lt_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ lt_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ lt_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ lt_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ lt_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ lt_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ lt_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ lt_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ lt_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ lt_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ lt_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ lt_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ lt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ lt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ lt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ lt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ lt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ lt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ lt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ lt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ lt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ lt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ lt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ lt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ lt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ lt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ lt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ lt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ lt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ lt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ lt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ lt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ lt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ lt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ lt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ lt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ lt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ lt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ lt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ lt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ gt_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ gt_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ gt_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ gt_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ gt_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ gt_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ gt_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ gt_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ gt_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ gt_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ gt_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ gt_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ gt_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ gt_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ gt_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ gt_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ gt_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ gt_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ gt_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ gt_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ gt_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ gt_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ gt_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ gt_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ gt_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ gt_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ gt_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ gt_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}

/**
 @if en
 @brief Integer comparison mask for le.
 @param[in] x Borrowed input array x.
 @param[in] y Borrowed input array y.
 @return New array. Check for NULL before use and release with array_free().
 @details Inputs remain caller-owned. Use valid shapes and indices. The result has separate storage. Precision and rounding depend on the selected element routine.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 array * result = array_le(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), le_dd(), le_dz(), le_zd()
 @else
 @brief 比較 le の整数判定配列。
 @param[in] x 呼出側所有の入力配列 x。
 @param[in] y 呼出側所有の入力配列 y。
 @return 新規配列。NULL を確認してから使用し、array_free() で解放する。
 @details 入力は呼出側所有。有効な形状と添字を用いる。 結果は別領域。精度と丸めは型別の要素処理に従う。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 array * result = array_le(x, y);
 @endcode
 @see array_is_scalar(), array_allocate_scalar(), le_dd(), le_dz(), le_zd()
 @endif
 */
array *array_le(array *x, array *y)
{
  array *z=NULL;
  if(x==NULL || y==NULL){ return z; }
  // 両方がスカラーの場合
  if(z==NULL && array_is_scalar(x) && array_is_scalar(y)){
    z=array_allocate_scalar('i');
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_dd(ARRAY_DVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_dz(ARRAY_DVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_zd(ARRAY_ZVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_zz(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_dr(ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_zr(ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_rd(ARRAY_RVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_rz(ARRAY_RVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_rr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_dc(ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_zc(ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_rc(ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_cd(ARRAY_CVEC0(x,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_cz(ARRAY_CVEC0(x,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_cr(ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_cc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_idr(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_izr(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_ird(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_irz(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_irr(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_idc(ARRAY_DVEC0(x,0),ARRAY_DVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_izc(ARRAY_ZVEC0(x,0),ARRAY_ZVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC0(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_irc(ARRAY_RVEC0(x,0),ARRAY_RVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ARRAY_IVEC0(z,0)=le_icd(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_DVEC0(y,0),ARRAY_DVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ARRAY_IVEC0(z,0)=le_icz(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_ZVEC0(y,0),ARRAY_ZVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ARRAY_IVEC0(z,0)=le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ARRAY_IVEC0(z,0)=le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC0(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ARRAY_IVEC0(z,0)=le_icr(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_RVEC0(y,0),ARRAY_RVEC1(y,0)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ARRAY_IVEC0(z,0)=le_icc(ARRAY_CVEC0(x,0),ARRAY_CVEC1(x,0),ARRAY_CVEC0(y,0),ARRAY_CVEC1(y,0)); }
  }
  // サイズが同じ場合
  if(z==NULL && array_same_dim_check(x,y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ le_dvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ le_dvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ le_zvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ le_zvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ le_dvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ le_zvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ le_rvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ le_rvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ le_rvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ le_dvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ le_zvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ le_rvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ le_cvec_dvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ le_cvec_zvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ le_cvec_rvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ le_cvec_cvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ le_idvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ le_izvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ le_irvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ le_irvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ le_irvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ le_idvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ le_izvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ le_irvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ le_icvec_idvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y),ARRAY_P0_D(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ le_icvec_izvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y),ARRAY_P0_Z(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P0_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P0_C(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ le_icvec_irvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y),ARRAY_P1_R(y)); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ le_icvec_icvec(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y),ARRAY_P1_C(y)); }
  }
  // yがスカラーの場合
  if(z==NULL && array_is_scalar(y)){
    z=array_allocate('i',ARRAY_NDIM(x),ARRAY_DIM_P(x));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ le_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ le_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ le_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ le_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ le_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ le_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ le_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ le_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ le_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ le_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ le_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ le_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ le_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ le_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ le_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ le_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ le_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ le_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ le_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ le_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ le_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ le_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(x),ARRAY_P0_D(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ le_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(x),ARRAY_P0_Z(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P0_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P0_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ le_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(x),ARRAY_P1_R(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ le_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_D(y)[0],ARRAY_P0_D(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ le_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_Z(y)[0],ARRAY_P0_Z(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P0_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P0_C(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ le_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_R(y)[0],ARRAY_P1_R(y)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ le_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(x),ARRAY_P1_C(x),ARRAY_P0_C(y)[0],ARRAY_P1_C(y)[0]); }
  }
  // xがスカラーの場合
  if(z==NULL && array_is_scalar(x)){
    z=array_allocate('i',ARRAY_NDIM(y),ARRAY_DIM_P(y));
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='d'){ ge_dvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='z'){ ge_zvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='d'){ ge_dvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='z'){ ge_zvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='r'){ ge_rvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='r'){ ge_rvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='d'){ ge_dvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='z'){ ge_zvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='r'){ ge_rvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='c'){ ge_cvec_dscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='c'){ ge_cvec_zscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='c'){ ge_cvec_rscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='d'){ ge_dvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='z'){ ge_zvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='r'){ ge_rvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='c'){ ge_cvec_cscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='R'){ ge_irvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='R'){ ge_irvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='R'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='R'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='d'){ ge_idvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='z'){ ge_izvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='r'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='c'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='R'){ ge_irvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='d' && ARRAY_TYPE(y)=='C'){ ge_icvec_idscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_D(x)[0],ARRAY_P0_D(x)[0]); }
    if(ARRAY_TYPE(x)=='z' && ARRAY_TYPE(y)=='C'){ ge_icvec_izscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_Z(x)[0],ARRAY_P0_Z(x)[0]); }
    if(ARRAY_TYPE(x)=='r' && ARRAY_TYPE(y)=='C'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P0_R(x)[0]); }
    if(ARRAY_TYPE(x)=='c' && ARRAY_TYPE(y)=='C'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P0_C(x)[0]); }
    if(ARRAY_TYPE(x)=='R' && ARRAY_TYPE(y)=='C'){ ge_icvec_irscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_R(x)[0],ARRAY_P1_R(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='d'){ ge_idvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_D(y),ARRAY_P0_D(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='z'){ ge_izvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_Z(y),ARRAY_P0_Z(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='r'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P0_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='c'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P0_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='R'){ ge_irvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_R(y),ARRAY_P1_R(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
    if(ARRAY_TYPE(x)=='C' && ARRAY_TYPE(y)=='C'){ ge_icvec_icscalar(ARRAY_SIZE(z),ARRAY_P0_I(z),ARRAY_P0_C(y),ARRAY_P1_C(y),ARRAY_P0_C(x)[0],ARRAY_P1_C(x)[0]); }
  }
  return z;
}


/** @} */

///////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */




//EOF
