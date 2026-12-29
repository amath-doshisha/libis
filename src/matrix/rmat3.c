/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_dmat.h"
#include"is_rvec.h"
#include"is_rmat3.h"

#include "libis_storage.h"

/**
 @file rmat3.c
 @if en
 @brief Three-dimensional arrays of multiprecision real values. See @ref rmulti.c, @ref rvec.c and @ref rmat.c.
 @else
 @brief 多倍長実数の 3 次元配列。@ref rmulti.c 、@ref rvec.c 、@ref rmat.c を参照。
 @endif
 */

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name rmulti型の3次元配列の初期化に関する関数 */
/** @{ */


/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA1 First storage dimension (row count including padding).
 @param[in] LDA2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat3_free() using the same dimensions.
 @details Initialize all components to NaN at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see rmat3.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat3_free() を呼んで解放する。
 @details 全成分を MPFR の既定精度の NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see rmat3.c
 @endif
 */
rmulti **libis_rmat3_allocate(int LDA1, int LDA2, int l)
{
  return libis_rvec_allocate(libis_count(libis_count(LDA1,LDA2),l));
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA1 First storage dimension (row count including padding).
 @param[in] LDA2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat3_free() using the same dimensions.
 @details Initialize all components to NaN. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_prec(LDA1, LDA2, l, prec);
 @endcode
 @see rmat3.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat3_free() を呼んで解放する。
 @details 全成分を NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_prec(LDA1, LDA2, l, prec);
 @endcode
 @see rmat3.c
 @endif
 */
rmulti **libis_rmat3_allocate_prec(int LDA1, int LDA2, int l, int prec)
{
  return libis_rvec_allocate_prec(libis_count(libis_count(LDA1,LDA2),l),prec);
}


/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB1 First storage dimension (row count including padding).
 @param[in] LDB2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @param[in] B Input B.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat3_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_clone(LDB1, LDB2, l, B);
 @endcode
 @see rmat3.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDB2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @param[in] B 入力 B。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat3_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_clone(LDB1, LDB2, l, B);
 @endcode
 @see rmat3.c
 @endif
 */
rmulti **libis_rmat3_allocate_clone(int LDB1, int LDB2, int l, rmulti **B)
{
  return libis_rvec_allocate_clone_rvec(libis_count(libis_count(LDB1,LDB2),l),B);
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] LDA1 First storage dimension (row count including padding).
 @param[in] LDA2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @param[in] B Input B.
 @param[in] LDB1 First storage dimension (row count including padding).
 @param[in] LDB2 Second storage dimension (column count including padding).
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @param[in] K Valid zero-based indices.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat3_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Entry (i,j,k) copies B at (I[i],J[j],K[k]). Supply valid source plane indices in K. The source plane count is not checked. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see libis_rvec_free()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @param[in] B 入力 B。
 @param[in] LDB1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDB2 第 2 格納寸法（余白を含む列数）。
 @param[in] I 範囲内の 0 始まりの添字。
 @param[in] J 範囲内の 0 始まりの添字。
 @param[in] K 範囲内の 0 始まりの添字。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat3_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 要素 (i,j,k) には B の (I[i],J[j],K[k]) を複製する。入力の面数は検査しないため、K には有効な面の添字を指定する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see libis_rvec_free()
 @endif
 */
rmulti **libis_rmat3_allocate_clone_index(int LDA1, int LDA2, int l, rmulti **B, int LDB1, int LDB2, int *I, int *J, int *K)
{
  int n=libis_count(libis_count(LDA1,LDA2),l);
  int plane=libis_count(LDB1,LDB2);
  if(!n) return libis_rvec_allocate(0);
  if(!plane || !I || !J || !K || !B) LIBIS_FAIL();
  rmulti **a=libis_checked_storage(1,n,sizeof *a);
  int used=0;
  for(int k=0;k<l;k++) for(int j=0;j<LDA2;j++) for(int i=0;i<LDA1;i++){
    if(I[i]<0 || I[i]>=LDB1 || J[j]<0 || J[j]>=LDB2 || K[k]<0) goto fail;
    int offset=J[j]*LDB1+I[i];
    if(K[k]>(INT_MAX-offset)/plane) goto fail;
    rmulti *value=B[K[k]*plane+offset];
    if(!value) goto fail;
    a[used]=libis_try_real(0,value);
    if(!a[used]) goto fail;
    used++;
  }
  return a;
fail:
  libis_rvec_free(used,a);
  LIBIS_FAIL();
}

/**
 @if en
 @brief Release the allocation.
 @param[in] LDA1 First storage dimension (row count including padding).
 @param[in] LDA2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @param[in] A Original allocation or NULL. Pass the original dimensions.
 @return NULL. All aliases become invalid.
 @details Release each element and then the pointer array.
 @code{.c}
 rmulti ** result = libis_rmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see libis_rmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @param[in] A 確保した領域または NULL。寸法は確保時と同じ値を渡す。
 @return NULL。別名参照も無効になる。
 @details 全要素を解放してからポインタ配列を解放する。
 @code{.c}
 rmulti ** result = libis_rmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see libis_rmfree()
 @endif
 */
rmulti **libis_rmat3_free(int LDA1, int LDA2, int l, rmulti **A)
{
  int i,j,k;
  if(A==NULL){ return NULL; }
  for(k=0; k<l; k++){
    for(j=0; j<LDA2; j++){
      for(i=0; i<LDA1; i++){
	MAT3(A,i,j,k,LDA1,LDA2)=libis_rmfree(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  free(A);
  return A=NULL;
}


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rround(MAT3(A,i,j,k,LDA1,LDA2),prec)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rround().
 @code{.c}
 libis_rmat3_round(m, n, l, A, LDA1, LDA2, prec);
 @endcode
 @see libis_rround()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rround(MAT3(A,i,j,k,LDA1,LDA2),prec)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rround() に従う。
 @code{.c}
 libis_rmat3_round(m, n, l, A, LDA1, LDA2, prec);
 @endcode
 @see libis_rround()
 @endif
 */
void libis_rmat3_round(int m, int n, int l, rmulti **A, int LDA1, int LDA2, int prec)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rround(MAT3(A,i,j,k,LDA1,LDA2),prec);
      }
    }
  }
}


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat3_clone(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat3_clone_index(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rclone_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Exchange. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rswap(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in,out] B Initial value and updated result.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rswap().
 @code{.c}
 libis_rmat3_swap(m, n, l, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rswap()
 @else
 @brief 交換。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rswap(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rswap() に従う。
 @code{.c}
 libis_rmat3_swap(m, n, l, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_rmat3_swap(int m, int n, int l, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rswap(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/** @} */


/////////////////////////////////////////////////////

/** @name rmulti型の3次元配列のメンバ変数に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_prec(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP1 Physical extent used in the offset below, in elements.
 @param[in] LDP2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rget_prec().
 @code{.c}
 libis_rmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_prec()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_prec(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDP2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rget_prec() に従う。
 @code{.c}
 libis_rmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_prec()
 @endif
 */
void libis_rmat3_get_prec(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_prec(MAT3(A,i,j,k,LDA1,LDA2));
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
 @return Maximum element precision in bits, or zero for empty input.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @return 最大の要素精度（ビット）。空の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rget_prec()
 @endif
 */
int libis_rmat3_get_prec_max(int m, int n, int l, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k,p,value=0;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	p=libis_rget_prec(MAT3(A,i,j,k,LDA1,LDA2));
	if(p>value){ value=p; }
      }
    }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_exp(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP1 Physical extent used in the offset below, in elements.
 @param[in] LDP2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rget_exp().
 @code{.c}
 libis_rmat3_get_exp(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_exp()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_exp(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDP2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rget_exp() に従う。
 @code{.c}
 libis_rmat3_get_exp(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_exp()
 @endif
 */
void libis_rmat3_get_exp(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_exp(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_sgn(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP1 Physical extent used in the offset below, in elements.
 @param[in] LDP2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rget_sgn().
 @code{.c}
 libis_rmat3_get_sgn(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_sgn()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_sgn(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDP2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rget_sgn() に従う。
 @code{.c}
 libis_rmat3_get_sgn(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_sgn()
 @endif
 */
void libis_rmat3_get_sgn(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(P,i,j,k,LDP1,LDP2)=libis_rget_sgn(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}


/** @} */


////////////////////////////////////////////////////////////////////////

/** @name rmulti型の3次元配列の入出力に関する関数 */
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
 @param[in] f MPFR conversion string a, b, e, f, g or uppercase equivalent, optionally prefixed by U, D, N, Z, Y or A. NULL and invalid strings select g.
 @param[in] digits Formatting precision. Values outside 0 through INT_MAX−7 select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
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
 @param[in] f MPFR の変換文字 a、b、e、f、g またはその大文字を表す文字列。先頭に U、D、N、Z、Y、A のいずれかを付けてもよい。NULL や不正な文字列は g とする。
 @param[in] digits 表示精度。0 から INT_MAX−7 の範囲外は 6 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
 @endcode
 @see mpfr_printf()
 @endif
 */
void libis_rmat3_print(int m, int n, int l, rmulti **A, int LDA1, int LDA2, const char *name, const char *f, int digits)
{
  int i,j,k,p;
  char format[128];
  const char *code=f ? f : "";
  if(code[0] && code[1] && strchr("UDNZYA",code[0])) code++;
  if(!code[0] || code[1] || !strchr("aAbBeEfFgG",code[0])) f="g";
  if(digits<0 || digits>INT_MAX-7) digits=6;
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){ p=3; }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){ p=7; }
  else{ p=3; }
  LIBIS_FORMAT(format,"%%%d.%dR%s ",digits+p,digits,f);
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s\n",name); }
  if(A==NULL) return;
  for(k=0; k<l; k++){
    for(i=0; i<m; i++){
      for(j=0; j<n; j++){
	mpfr_printf(format,MAT3(A,i,j,k,LDA1,LDA2));
      }
      printf("\n");
    }
    printf("\n");
  }
}

/** @} */

/////////////////////////////////////////////////////////

/** @name rmulti型の3次元配列の値の設定に関する関数 */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat3_set_d(int m, int n, int l, rmulti **B, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_s().
 @code{.c}
 libis_rmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_s()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_s() に従う。
 @code{.c}
 libis_rmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_s()
 @endif
 */
void libis_rmat3_set_s(int m, int n, int l, rmulti **B, int LDB1, int LDB2, char **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_d(MAT3(A,i,j,k,LDA1,LDA2),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_d(MAT3(A,i,j,k,LDA1,LDA2),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat3_set_all_d(int m, int n, int l, rmulti **A, int LDA1, int LDA2, double a)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_d(MAT3(A,i,j,k,LDA1,LDA2),a);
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
 libis_rmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rmat3_set_all_d()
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
 libis_rmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rmat3_set_all_d()
 @endif
 */
void libis_rmat3_set_zeros(int m, int n, int l, rmulti **A, int LDA1, int LDA2)
{
  libis_rmat3_set_all_d(m,n,l,A,LDA1,LDA2,0);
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
 libis_rmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rmat3_set_all_d()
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
 libis_rmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rmat3_set_all_d()
 @endif
 */
void libis_rmat3_set_ones(int m, int n, int l, rmulti **A, int LDA1, int LDA2)
{
  libis_rmat3_set_all_d(m,n,l,A,LDA1,LDA2,1);
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_nan().
 @code{.c}
 libis_rmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rset_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_nan() に従う。
 @code{.c}
 libis_rmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rset_nan()
 @endif
 */
void libis_rmat3_set_nan(int m, int n, int l, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_inf(MAT3(A,i,j,k,LDA1,LDA2),1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_inf().
 @code{.c}
 libis_rmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rset_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_inf(MAT3(A,i,j,k,LDA1,LDA2),1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_inf() に従う。
 @code{.c}
 libis_rmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_rset_inf()
 @endif
 */
void libis_rmat3_set_inf(int m, int n, int l, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_inf(MAT3(A,i,j,k,LDA1,LDA2),1);
      }
    }
  }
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
 libis_rmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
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
 libis_rmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
 @endif
 */
void libis_rmat3_set_rand(int m, int n, int l, rmulti **A, int LDA1, int LDA2, double a, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_rand(MAT3(A,i,j,k,LDA1,LDA2));
	libis_rmul_rd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),a);
	libis_radd_rd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}





////////////////////////////////////////////////////////////////////////


/** @name rmulti型の3次元配列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_rget_d(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_rmat3_get_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_rget_d(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_rmat3_get_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_rmat3_get_d(int m, int n, int l, double *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_rget_d(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型の3次元配列の数学関数に関する関数 */
/** @{ */


/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat3_copy(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat3_copy_index(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rset_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat3_index_copy(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rneg_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rneg_r().
 @code{.c}
 libis_rmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rneg_r()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rneg_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rneg_r() に従う。
 @code{.c}
 libis_rmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rneg_r()
 @endif
 */
void libis_rmat3_neg(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rneg_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rmat3_add(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rmat3_add_r(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_radd_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat3_sub(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat3_sub_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat3_sub_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rsub_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

//追加

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rsub_rd().
 @code{.c}
 libis_rmat3_sub_d2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rsub_rd()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rsub_rd() に従う。
 @code{.c}
 libis_rmat3_sub_d2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rsub_rd()
 @endif
 */
void libis_rmat3_sub_d2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rsub_rd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

//ここまで

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rmat3_mul(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rmat3_mul_r(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rmul_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}



/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rfloor_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rfloor_r().
 @code{.c}
 libis_rmat3_floor(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rfloor_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rfloor_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rfloor_r() に従う。
 @code{.c}
 libis_rmat3_floor(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rfloor_r()
 @endif
 */
void libis_rmat3_floor(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rfloor_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//ここまで

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rabs_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rabs_r().
 @code{.c}
 libis_rmat3_abs(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rabs_r()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rabs_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rabs_r() に従う。
 @code{.c}
 libis_rmat3_abs(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rabs_r()
 @endif
 */
void libis_rmat3_abs(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rabs_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//編集済み

/**
 @if en
 @brief Base-10 logarithm. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rlog10_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rlog10_r().
 @code{.c}
 libis_rmat3_log10(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rlog10_r()
 @else
 @brief 常用対数。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rlog10_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rlog10_r() に従う。
 @code{.c}
 libis_rmat3_log10(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rlog10_r()
 @endif
 */
void libis_rmat3_log10(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rlog10_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Sum the entries per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Store n consecutive column results starting at offset k*LDB1*LDB2 for each plane k.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_sum_rmat()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 各面 k で、位置 k*LDB1*LDB2 から連続する n 要素に列ごとの結果を格納する。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_sum_rmat()
 @endif
 */
void libis_rmat3_sum(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_rvec_sum_rmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

//ここまで

/**
 @if en
 @brief Maximum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Store n consecutive column results starting at offset k*LDB1*LDB2 for each plane k.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_max_rmat()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 各面 k で、位置 k*LDB1*LDB2 から連続する n 要素に列ごとの結果を格納する。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_max_rmat()
 @endif
 */
void libis_rmat3_max(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_rvec_max_rmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

//追加

/**
 @if en
 @brief Select A where A > B, otherwise B, including ties and unordered pairs.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] C Result storage for C.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] LDC2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat3_max2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_rr(), libis_rset_r()
 @else
 @brief 各要素で A > B なら A、同値や NaN により比較不能な場合を含むそれ以外では B を選ぶ。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] C 結果 C の格納先。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] LDC2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat3_max2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmat3_max2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	if(libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))){
	  //A>B
	  libis_rset_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
	}else{
	  //A<=B
	  libis_rset_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(B,i,j,k,LDB1,LDB2));
	}
      }
    }
  }
}
//ここまで

/**
 @if en
 @brief Minimum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[out] B Store n consecutive column results starting at offset k*LDB1*LDB2 for each plane k.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_min_rmat()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[out] B 各面 k で、位置 k*LDB1*LDB2 から連続する n 要素に列ごとの結果を格納する。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rvec_min_rmat()
 @endif
 */
void libis_rmat3_min(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_rvec_min_rmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat3_div(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat3_div_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat3_div_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rdiv_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rmat3_pow(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rmat3_pow_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rmat3_pow_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rpow_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

//追加

/**
 @if en
 @brief Truncate each entry toward zero to the specified number of significant digits in base 10.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Digit count truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rtrunc10_r().
 @code{.c}
 libis_rmat3_trunc10(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rtrunc10_r()
 @else
 @brief 各要素を 10 進の指定有効桁数でゼロ方向に切り捨てる。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rtrunc10_r() に従う。
 @code{.c}
 libis_rmat3_trunc10(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rtrunc10_r()
 @endif
 */
void libis_rmat3_trunc10(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k,digits=libis_int_from_double(b);
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rtrunc10_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),digits);
      }
    }
  }
}

/**
 @if en
 @brief Truncate each entry toward zero to the specified number of significant digits in base 2.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Digit count truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rtrunc2_r().
 @code{.c}
 libis_rmat3_trunc2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rtrunc2_r()
 @else
 @brief 各要素を 2 進の指定有効桁数でゼロ方向に切り捨てる。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rtrunc2_r() に従う。
 @code{.c}
 libis_rmat3_trunc2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_rtrunc2_r()
 @endif
 */
void libis_rmat3_trunc2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k,digits=libis_int_from_double(b);
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rtrunc2_r(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),digits);
      }
    }
  }
}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name rmulti型の3次元配列の要素の比較に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_ris_nan().
 @code{.c}
 libis_isnan_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_ris_nan() に従う。
 @code{.c}
 libis_isnan_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_nan()
 @endif
 */
void libis_isnan_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_inf(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_ris_inf().
 @code{.c}
 libis_isinf_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_inf(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_ris_inf() に従う。
 @code{.c}
 libis_isinf_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_inf()
 @endif
 */
void libis_isinf_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_inf(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_number(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_ris_number().
 @code{.c}
 libis_isnumber_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_number()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_number(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_ris_number() に従う。
 @code{.c}
 libis_isnumber_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_ris_number()
 @endif
 */
void libis_isnumber_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_ris_number(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_rr()
 @endif
 */
void libis_eq_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_rr()
 @endif
 */
void libis_eq_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_rr()
 @endif
 */
void libis_ne_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_rr()
 @endif
 */
void libis_ne_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_rr()
 @endif
 */
void libis_ge_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_rr()
 @endif
 */
void libis_ge_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_rr()
 @endif
 */
void libis_gt_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_rr()
 @endif
 */
void libis_gt_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_rr()
 @endif
 */
void libis_le_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_rr()
 @endif
 */
void libis_le_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_rr()
 @endif
 */
void libis_lt_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_rr()
 @endif
 */
void libis_lt_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name rmulti型の写像に関する関数 */
/** @{ */

/** @} */

//EOF
