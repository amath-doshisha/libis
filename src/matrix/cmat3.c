/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dcomplex.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_rmat.h"
#include"is_rmat3.h"
#include"is_zmat.h"
#include"is_dmat.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_cmat3.h"
#include"is_func.h"

#include "libis_storage.h"

/**
 @file  cmat3.c
 @brief 多倍長精度複素数型cmultiの3次元配列に関する関数の定義
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////


/** @name icmulti型の3次元配列値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] l Dimension l.
 @return Owned storage. Check for NULL and release with cmat3_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `cvec_allocate(libis_count(libis_count(LDA1,LDA2),l))`.
 @code{.c}
 cmulti ** result = cmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see cmat3.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] l 寸法 l。
 @return 呼出側所有。NULL を確認し、cmat3_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `cvec_allocate(libis_count(libis_count(LDA1,LDA2),l))`。
 @code{.c}
 cmulti ** result = cmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see cmat3.c
 @endif
 */
cmulti **cmat3_allocate(int LDA1, int LDA2, int l)
{
  return cvec_allocate(libis_count(libis_count(LDA1,LDA2),l));
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] l Dimension l.
 @param[in] B Input B.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @return Owned storage. Check for NULL and release with cmat3_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `cvec_allocate(0)`, `a`.
 @code{.c}
 cmulti ** result = cmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see cvec_free()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] l 寸法 l。
 @param[in] B 入力 B。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @param[in] J 範囲内の 0 始まりの添字。
 @param[in] K 範囲内の 0 始まりの添字。
 @return 呼出側所有。NULL を確認し、cmat3_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `cvec_allocate(0)`, `a`。
 @code{.c}
 cmulti ** result = cmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see cvec_free()
 @endif
 */
cmulti **cmat3_allocate_clone_index(int LDA1, int LDA2, int l, cmulti **B, int LDB1, int LDB2, int *I, int *J, int *K)
{
  int n=libis_count(libis_count(LDA1,LDA2),l);
  int plane=libis_count(LDB1,LDB2);
  if(!n) return cvec_allocate(0);
  if(!plane || !I || !J || !K || !B) LIBIS_FAIL();
  cmulti **a=libis_checked_storage(1,n,sizeof *a);
  int used=0;
  for(int k=0;k<l;k++) for(int j=0;j<LDA2;j++) for(int i=0;i<LDA1;i++){
    if(I[i]<0 || I[i]>=LDB1 || J[j]<0 || J[j]>=LDB2 || K[k]<0) goto fail;
    int offset=J[j]*LDB1+I[i];
    if(K[k]>(INT_MAX-offset)/plane) goto fail;
    cmulti *value=B[K[k]*plane+offset];
    if(!value) goto fail;
    a[used]=libis_try_complex(0,value,NULL);
    if(!a[used]) goto fail;
    used++;
  }
  return a;
fail:
  cvec_free(used,a);
  LIBIS_FAIL();
}

/**
 @if en
 @brief Release the allocation.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] l Dimension l.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `A=NULL`.
 @code{.c}
 cmulti ** result = cmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] l 寸法 l。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `A=NULL`。
 @code{.c}
 cmulti ** result = cmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see cmfree()
 @endif
 */
cmulti **cmat3_free(int LDA1, int LDA2, int l, cmulti **A)
{
  int i,j,k;
  if(A==NULL) return NULL;
  for(k=0; k<l; k++){
    for(j=0; j<LDA2; j++){
      for(i=0; i<LDA1; i++){
	MAT3(A,i,j,k,LDA1,LDA2)=cmfree(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cclone_c()
 @endif
 */
void cmat3_clone(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] J 範囲内の添字列（0 始まり）。
 @param[in] K 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cclone_c()
 @endif
 */
void cmat3_clone_index(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の3次元配列のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(P,i,j,k,LDP1,LDP2)=cget_prec(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP1 Physical extent used in the offset below, in elements.
 @param[in] LDP2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cget_prec().
 @code{.c}
 cmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see cget_prec()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(P,i,j,k,LDP1,LDP2)=cget_prec(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDP2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cget_prec() に従う。
 @code{.c}
 cmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see cget_prec()
 @endif
 */
void cmat3_get_prec(int m, int n, int l, int *P, int LDP1, int LDP2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(P,i,j,k,LDP1,LDP2)=cget_prec(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @return Largest significand precision in bits (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = cmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @return 仮数精度の最大値（ビット）（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = cmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cget_prec()
 @endif
 */
int cmat3_get_prec_max(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int value,p,i=0,j=0,k=0;
  value=cget_prec(MAT3(A,i,j,k,LDA1,LDA2));
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	p=cget_prec(MAT3(A,i,j,k,LDA1,LDA2));
	if(p>value){ value=p; }
      }
    }
  }
  return value;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] name Display label.
 @param[in] f Input f.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
 @endcode
 @see mpfr_printf()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] f 入力 f。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
 @endcode
 @see mpfr_printf()
 @endif
 */
void cmat3_print(int m, int n, int l, cmulti **A, int LDA1, int LDA2, const char *name, const char *f, int digits)
{
  int i,j,k,p;
  char format[128];
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){
    p=3;
    LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s  ",digits+p,digits,f,digits+p,digits,f);
  }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){
    p=7;
    LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s  ",digits+p,digits,f,digits+p,digits,f);
  }
  else{
    p=3;
    LIBIS_FORMAT(format,"(%%%d.%dR%s, %%%d.%dR%s) ",digits+p,digits,f,digits+p,digits,f);
  }
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s\n",name); }
  if(A==NULL || m<=0 || n<=0) return;
  for(k=0; k<l; k++){
    for(i=0; i<m; i++){
      for(j=0; j<n; j++){
	mpfr_printf(format,C_R(MAT3(A,i,j,k,LDA1,LDA2)),C_I(MAT3(A,i,j,k,LDA1,LDA2)));
      }
      printf("\n");
    }
  }
}


/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の値の設定に関する関数 */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cmat3_set_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cmat3_set_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_z()
 @endif
 */
void cmat3_set_z(int m, int n, int l, cmulti **B, int LDB1, int LDB2, dcomplex *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_d()
 @endif
 */
void cmat3_set_d(int m, int n, int l, cmulti **B, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_s().
 @code{.c}
 cmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_s()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_s() に従う。
 @code{.c}
 cmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_s()
 @endif
 */
void cmat3_set_s(int m, int n, int l, cmulti **B, int LDB1, int LDB2, char **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_z(MAT3(A,i,j,k,LDA1,LDA2),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cmat3_set_all_z(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_z(MAT3(A,i,j,k,LDA1,LDA2),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cmat3_set_all_z(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see cset_z()
 @endif
 */
void cmat3_set_all_z(int m, int n, int l, cmulti **A, int LDA1, int LDA2, dcomplex a)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_z(MAT3(A,i,j,k,LDA1,LDA2),a);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_dd().
 @code{.c}
 cmat3_set_all_dd(m, n, l, A, LDA1, LDA2, a_r, a_i);
 @endcode
 @see cset_dd()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_dd() に従う。
 @code{.c}
 cmat3_set_all_dd(m, n, l, A, LDA1, LDA2, a_r, a_i);
 @endcode
 @see cset_dd()
 @endif
 */
void cmat3_set_all_dd(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a_r, double a_i)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_d(MAT3(A,i,j,k,LDA1,LDA2),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_d(MAT3(A,i,j,k,LDA1,LDA2),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see cset_d()
 @endif
 */
void cmat3_set_all_d(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_d(MAT3(A,i,j,k,LDA1,LDA2),a);
      }
    }
  }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] A Result storage for A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cmat3_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] A 結果 A の格納先。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cmat3_set_all_d()
 @endif
 */
void cmat3_set_zeros(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  cmat3_set_all_d(m,n,l,A,LDA1,LDA2,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] A Result storage for A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cmat3_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] A 結果 A の格納先。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cmat3_set_all_d()
 @endif
 */
void cmat3_set_ones(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  cmat3_set_all_d(m,n,l,A,LDA1,LDA2,1);
}

/**
 @if en
 @brief Generate pseudorandom entries with scale a and offset b.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] A Result storage for A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cd()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] A 結果 A の格納先。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cd()
 @endif
 */
void cmat3_set_rand(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_rand(MAT3(A,i,j,k,LDA1,LDA2));
	cmul_cd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),a);
	cadd_cd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_nan().
 @code{.c}
 cmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cset_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_nan() に従う。
 @code{.c}
 cmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cset_nan()
 @endif
 */
void cmat3_set_nan(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_inf().
 @code{.c}
 cmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cset_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_inf() に従う。
 @code{.c}
 cmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see cset_inf()
 @endif
 */
void cmat3_set_inf(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1);
      }
    }
  }
}



////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=cget_z(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cget_z().
 @code{.c}
 cmat3_get_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cget_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=cget_z(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cget_z() に従う。
 @code{.c}
 cmat3_get_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cget_z()
 @endif
 */
void cmat3_get_z(int m, int n, int l, dcomplex *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=cget_z(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の要素の配置に関する関数 */
/** @{ */

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の自動精度調整モードが機能する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_c()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_c()
 @endif
 */
void cmat3_copy(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_r().
 @code{.c}
 cmat3_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_r() に従う。
 @code{.c}
 cmat3_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cset_r()
 @endif
 */
void cmat3_copy_rmat3(int m, int n, int l, cmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_rr().
 @code{.c}
 cmat3_copy_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_rr() に従う。
 @code{.c}
 cmat3_copy_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cset_rr()
 @endif
 */
void cmat3_copy_rmat3_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_rr().
 @code{.c}
 cmat3_copy_r_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_rr() に従う。
 @code{.c}
 cmat3_copy_r_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cset_rr()
 @endif
 */
void cmat3_copy_r_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_rr().
 @code{.c}
 cmat3_copy_rmat3_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_rr() に従う。
 @code{.c}
 cmat3_copy_rmat3_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cset_rr()
 @endif
 */
void cmat3_copy_rmat3_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}
//ここまで

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_c()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] J 範囲内の添字列（0 始まり）。
 @param[in] K 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_c()
 @endif
 */
void cmat3_copy_index(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] J 範囲内の添字列（0 始まり）。
 @param[in] K 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_c()
 @endif
 */
void cmat3_index_copy(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cset_r().
 @code{.c}
 cmat3_index_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] J 範囲内の添字列（0 始まり）。
 @param[in] K 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cset_r() に従う。
 @code{.c}
 cmat3_index_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see cset_r()
 @endif
 */
void cmat3_index_copy_rmat3(int m, int n, int l, cmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}


/**
 @if en
 @brief Real part. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 cmat3_real(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rset_r()
 @else
 @brief 実部。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 cmat3_real(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rset_r()
 @endif
 */
void cmat3_real(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)));
      }
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 cmat3_imag(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rset_r()
 @else
 @brief 虚部。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 cmat3_imag(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rset_r()
 @endif
 */
void cmat3_imag(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)));
      }
    }
  }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cconj_c().
 @code{.c}
 cmat3_conj(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cconj_c()
 @else
 @brief 複素共役。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cconj_c() に従う。
 @code{.c}
 cmat3_conj(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cconj_c()
 @endif
 */
void cmat3_conj(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cneg_c().
 @code{.c}
 cmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cneg_c()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cneg_c() に従う。
 @code{.c}
 cmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cneg_c()
 @endif
 */
void cmat3_neg(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cadd_cc()
 @endif
 */
void cmat3_add(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cmat3_add_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cmat3_add_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cadd_cr()
 @endif
 */
void cmat3_add_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cc()
 @endif
 */
void cmat3_add_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cr()
 @endif
 */
void cmat3_add_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 rmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 rmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cadd_cr()
 @endif
 */
void rmat3_add_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat3_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 rmat3_sub_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 rmat3_sub_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_rc()
 @endif
 */
void rmat3_sub_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cmat3_sub_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cmat3_sub_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see csub_cr()
 @endif
 */
void cmat3_sub_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat3_sub_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat3_sub_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 cmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 cmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_rc()
 @endif
 */
void cmat3_sub_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_cr()
 @endif
 */
void cmat3_sub_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 rmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 rmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see csub_cr()
 @endif
 */
void rmat3_sub_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 rmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 rmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see csub_rc()
 @endif
 */
void rmat3_sub_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cmul_cc()
 @endif
 */
void cmat3_mul(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cmat3_mul_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cmat3_mul_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cmul_cr()
 @endif
 */
void cmat3_mul_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cc()
 @endif
 */
void cmat3_mul_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cr()
 @endif
 */
void cmat3_mul_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 rmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 rmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cmul_cr()
 @endif
 */
void rmat3_mul_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/** @} */

///////////////////////////////////

/** @name cmulti型の3次元配列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow rabs_c().
 @code{.c}
 cmat3_abs(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see rabs_c()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは rabs_c() に従う。
 @code{.c}
 cmat3_abs(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see rabs_c()
 @endif
 */
void cmat3_abs(int m, int n, int l, rmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cabsc_c().
 @code{.c}
 cmat3_absc(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see cabsc_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cabsc_c() に従う。
 @code{.c}
 cmat3_absc(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see cabsc_c()
 @endif
 */
void cmat3_absc(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//ここまで

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow rarg_c().
 @code{.c}
 cmat3_arg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rarg_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは rarg_c() に従う。
 @code{.c}
 cmat3_arg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see rarg_c()
 @endif
 */
void cmat3_arg(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief Sum the entries per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Result storage for B.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_sum_cmat()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 結果 B の格納先。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_sum_cmat()
 @endif
 */
void cmat3_sum(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    cvec_sum_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

//ここまで

/**
 @if en
 @brief Maximum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Result storage for B.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_max_cmat()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 結果 B の格納先。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_max_cmat()
 @endif
 */
void cmat3_max(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    cvec_max_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Minimum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Result storage for B.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_min_cmat()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 結果 B の格納先。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cvec_min_cmat()
 @endif
 */
void cmat3_min(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    cvec_min_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat3_div(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 cmat3_div_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 cmat3_div_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_cr()
 @endif
 */
void cmat3_div_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 rmat3_div_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 rmat3_div_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cdiv_rc()
 @endif
 */
void rmat3_div_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat3_div_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 cmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 cmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_cr()
 @endif
 */
void cmat3_div_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 rmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 rmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cdiv_rc()
 @endif
 */
void rmat3_div_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat3_div_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 cmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 cmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_rc()
 @endif
 */
void cmat3_div_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 rmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 rmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cdiv_cr()
 @endif
 */
void rmat3_div_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_cc()
 @endif
 */
void cmat3_pow(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 cmat3_pow_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 cmat3_pow_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_cr()
 @endif
 */
void cmat3_pow_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 rmat3_pow_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 rmat3_pow_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see cpow_rc()
 @endif
 */
void rmat3_pow_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_cc()
 @endif
 */
void cmat3_pow_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 cmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 cmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_cr()
 @endif
 */
void cmat3_pow_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 rmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 rmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cpow_rc()
 @endif
 */
void rmat3_pow_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_cc()
 @endif
 */
void cmat3_pow_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 cmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 cmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_rc()
 @endif
 */
void cmat3_pow_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 rmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 rmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see cpow_cr()
 @endif
 */
void rmat3_pow_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cexp10_floor_log10_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cexp10_floor_log10_abs_sub().
 @code{.c}
 cmat3_exp10_floor_log10_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cexp10_floor_log10_abs_sub()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cexp10_floor_log10_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cexp10_floor_log10_abs_sub() に従う。
 @code{.c}
 cmat3_exp10_floor_log10_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cexp10_floor_log10_abs_sub()
 @endif
 */
void cmat3_exp10_floor_log10_abs_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cexp10_floor_log10_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `cexp2_floor_log2_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cexp2_floor_log2_abs_sub().
 @code{.c}
 cmat3_exp2_floor_log2_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cexp2_floor_log2_abs_sub()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `cexp2_floor_log2_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cexp2_floor_log2_abs_sub() に従う。
 @code{.c}
 cmat3_exp2_floor_log2_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see cexp2_floor_log2_abs_sub()
 @endif
 */
void cmat3_exp2_floor_log2_abs_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	cexp2_floor_log2_abs_sub(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

//ここまで
/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の要素の比較に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=cis_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cis_nan().
 @code{.c}
 isnan_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=cis_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cis_nan() に従う。
 @code{.c}
 isnan_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_nan()
 @endif
 */
void isnan_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=cis_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=cis_inf(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cis_inf().
 @code{.c}
 isinf_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=cis_inf(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cis_inf() に従う。
 @code{.c}
 isinf_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_inf()
 @endif
 */
void isinf_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=cis_inf(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=cis_number(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow cis_number().
 @code{.c}
 isnumber_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_number()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=cis_number(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは cis_number() に従う。
 @code{.c}
 isnumber_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see cis_number()
 @endif
 */
void isnumber_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=cis_number(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 eq_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see eq_cc()
 @endif
 */
void eq_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 eq_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see eq_cr()
 @endif
 */
void eq_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 eq_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cc()
 @endif
 */
void eq_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 eq_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cr()
 @endif
 */
void eq_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 eq_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see eq_cr()
 @endif
 */
void eq_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 ne_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ne_cc()
 @endif
 */
void ne_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 ne_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ne_cr()
 @endif
 */
void ne_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 ne_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cc()
 @endif
 */
void ne_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 ne_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cr()
 @endif
 */
void ne_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 ne_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ne_cr()
 @endif
 */
void ne_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 ge_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ge_cc()
 @endif
 */
void ge_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 ge_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see ge_cr()
 @endif
 */
void ge_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 ge_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_cc()
 @endif
 */
void ge_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 ge_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_cr()
 @endif
 */
void ge_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 ge_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see ge_rc()
 @endif
 */
void ge_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 gt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see gt_cc()
 @endif
 */
void gt_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 gt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see gt_cr()
 @endif
 */
void gt_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 gt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_cc()
 @endif
 */
void gt_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 gt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_cr()
 @endif
 */
void gt_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 gt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see gt_rc()
 @endif
 */
void gt_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは le_cc() に従う。判定値の丸めなし。
 @code{.c}
 le_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see le_cc()
 @endif
 */
void le_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは le_cr() に従う。判定値の丸めなし。
 @code{.c}
 le_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see le_cr()
 @endif
 */
void le_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは le_cc() に従う。判定値の丸めなし。
 @code{.c}
 le_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_cc()
 @endif
 */
void le_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=le_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは le_cr() に従う。判定値の丸めなし。
 @code{.c}
 le_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_cr()
 @endif
 */
void le_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=le_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=le_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=le_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは le_rc() に従う。判定値の丸めなし。
 @code{.c}
 le_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see le_rc()
 @endif
 */
void le_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=le_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 lt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see lt_cc()
 @endif
 */
void lt_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 lt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see lt_cr()
 @endif
 */
void lt_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 lt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_cc()
 @endif
 */
void lt_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 lt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_cr()
 @endif
 */
void lt_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Integer mask (1 true, 0 false).
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 lt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see lt_rc()
 @endif
 */
void lt_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name cmulti型の写像に関する関数 */
/** @{ */

/** @} */

//EOF
