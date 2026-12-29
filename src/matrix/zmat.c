/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>

#include"is_macros.h"
#include "libis_storage.h"
#include"is_strings.h"
#include"is_svec.h"
#include"is_ivec.h"
#include"is_zvec.h"
#include"is_zmat.h"
#include"is_dmat.h"
#include"mt19937ar.h"

//////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000


//////////////////////////////////////////

/**
 @if en
 @brief Allocate element storage.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @return Owned storage. Check for NULL and release with libis_zmat_free().
 @details Entries are uninitialized. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 dcomplex* result = libis_zmat_allocate(m, n);
 @endcode
 @see zmat.c
 @else
 @brief 要素領域を確保。
 @param[in] m 行数。
 @param[in] n 列数。
 @return 呼出側所有。NULL を確認し、libis_zmat_free() で解放する。
 @details 要素は未初期化。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dcomplex* result = libis_zmat_allocate(m, n);
 @endcode
 @see zmat.c
 @endif
 */
dcomplex* libis_zmat_allocate(int m, int n)
{
  return (dcomplex*)libis_checked_storage(m,n,sizeof(dcomplex));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation or NULL. Assign the return value to the caller’s pointer to clear it.
 @code{.c}
 dcomplex* result = libis_zmat_free(A);
 @endcode
 @see zmat.c
 @else
 @brief 確保した領域を解放。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保した領域または NULL を渡す。呼出側のポインタを NULL にするには戻り値を代入する。
 @code{.c}
 dcomplex* result = libis_zmat_free(A);
 @endcode
 @see zmat.c
 @endif
 */
dcomplex* libis_zmat_free(dcomplex *A)
{
  if(A==NULL) return NULL;
  free(A);
  return A=NULL;
}

// A=zeros(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(A,i,j,LDA),0,0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(A,i,j,LDA),0,0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_set_zeros(int m, int n, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(A,i,j,LDA),0,0);
    }
  }
}

// A=ones(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(A,i,j,LDA),1,0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(A,i,j,LDA),1,0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_set_ones(int m, int n, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(A,i,j,LDA),1,0);
    }
  }
}

// A=ones(m,n)*a
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=a`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=a` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_set_all_z(int m, int n, dcomplex *A, int LDA, dcomplex a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=a;
    }
  }
}

// A=ones(m,n)*a
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(A,i,j,LDA),a,0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(A,i,j,LDA),a,0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_set_all_d(int m, int n, dcomplex *A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(A,i,j,LDA),a,0);
    }
  }
}

// A=eye(m,n); % identity matrix
/**
 @if en
 @brief Set the identity pattern.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_set_eye(m, n, A, LDA);
 @endcode
 @see zmat.c
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_set_eye(m, n, A, LDA);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_set_eye(int m, int n, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){
	Z_SET(MAT(A,i,j,LDA),1,0);
      }
      else{
	Z_SET(MAT(A,i,j,LDA),0,0);
      }
    }
  }
}

// A=rand(m,n)*a+b
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(A,i,j,LDA),libis_genrand_real3()*a+b,libis_genrand_real3()*a+b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Scale factor for each random sample.
 @param[in] b Offset added after scaling.
 @details Use column-major storage with leading dimension LDA. The real and imaginary parts use successive draws in that order. Each draw u lies in (0,1) before evaluating a*u+b in double precision. No return value.
 @code{.c}
 libis_zmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_genrand_real3()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(A,i,j,LDA),libis_genrand_real3()*a+b,libis_genrand_real3()*a+b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 各乱数に掛ける係数。
 @param[in] b 倍率を掛けた後に加える値。
 @details 列間隔 LDA の列優先格納を使う。実部と虚部にはこの順に連続する二つの乱数を使う。乱数 u は開区間 (0,1) にあり、a*u+b を double 精度で評価する。戻り値なし。
 @code{.c}
 libis_zmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_genrand_real3()
 @endif
 */
void libis_zmat_set_rand(int m, int n, dcomplex *A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(A,i,j,LDA),libis_genrand_real3()*a+b,libis_genrand_real3()*a+b);
    }
  }
}

////////////////////////////////

/**
 @if en
 @brief Real part. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=Z_R(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dmat_real_zmat(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 実部。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=Z_R(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dmat_real_zmat(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dmat_real_zmat(int m, int n, double *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=Z_R(MAT(A,i,j,LDA));
    }
  }
}


////////////////////////////////////////////////////////////////

// A(:,k) <-> A(:,l)
/**
 @if en
 @brief Swap columns k and l. Out-of-range indices leave A unchanged.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k First zero-based column index.
 @param[in] l Second zero-based column index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_zvec_swap()
 @else
 @brief 列 k と l を交換する。範囲外の添字なら A を変更しない。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の列番号（0 始まり）。
 @param[in] l 二つ目の列番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_zvec_swap()
 @endif
 */
void libis_zmat_swap_columns(int m, int n, dcomplex *A, int LDA, int k, int l)
{
  if(k>=0 && l>=0 && k<n && l<n && k!=l){
    libis_zvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
  }
}

// A(k,:) <-> A(l,:)
/**
 @if en
 @brief Exchange rows.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k First zero-based row index.
 @param[in] l Second zero-based row index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see zmat.c
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の行番号（0 始まり）。
 @param[in] l 二つ目の行番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_swap_rows(int m, int n, dcomplex *A, int LDA, int k, int l)
{
  int j;
  dcomplex a;
  if(k>=0 && l>=0 && k<m && l<m){
    for(j=0; j<n; j++){
      a=MAT(A,k,j,LDA);
      MAT(A,k,j,LDA)=MAT(A,l,j,LDA);
      MAT(A,l,j,LDA)=a;
    }
  }
}

////////////////////////////////////////////////////////////////

// B=A
/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_copy(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=MAT(A,i,j,LDA);
    }
  }
}

// B=A
/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(B,i,j,LDB),MAT(A,i,j,LDA),0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_copy_dmat(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(B,i,j,LDB),MAT(A,i,j,LDA),0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_copy_dmat(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_copy_dmat(int m, int n, dcomplex *B, int LDB, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(B,i,j,LDB),MAT(A,i,j,LDA),0);
    }
  }
}

// B=A^T
/**
 @if en
 @brief Copy. For `0 <= i < m, 0 <= j < n`, evaluate `MAT(B,j,i,LDB)=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable. A is m by n and B is n by m.
 @code{.c}
 libis_zmat_copy_t(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= i < m, 0 <= j < n` の各添字で `MAT(B,j,i,LDB)=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_zmat_copy_t(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_copy_t(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,j,i,LDB)=MAT(A,i,j,LDA);
    }
  }
}

// B=A'
/**
 @if en
 @brief Copy. For `0 <= i < m, 0 <= j < n`, evaluate `Z_SET_CONJ(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable. A is m by n and B is n by m.
 @code{.c}
 libis_zmat_copy_ct(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= i < m, 0 <= j < n` の各添字で `Z_SET_CONJ(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_zmat_copy_ct(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_copy_ct(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      Z_SET_CONJ(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

////////////////////////////////////////////////////////////////

// B(:,j)=A(:,I(j)) for 0<=j<n
/**
 @if en
 @brief Copy from the indexed source.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_zvec_copy_zvec()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_zvec_copy_zvec()
 @endif
 */
void libis_zmat_copy_col_index(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA, int *I)
{
  int j;
  for(j=0; j<n; j++){
    libis_zvec_copy_zvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
  }
}

////////////////////////////////////////////////////////////////

// New column j takes original column I[j] for 0 <= j < n.
/**
 @if en
 @brief Permute entries using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Permutation of 0 through n−1. Output column j takes input column I[j].
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_zmat_allocate(), libis_zmat_copy_col_index(), libis_zmat_copy(), libis_zmat_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 から n−1 までの置換。出力の列 j に入力の列 I[j] を移す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_zmat_allocate(), libis_zmat_copy_col_index(), libis_zmat_copy(), libis_zmat_free()
 @endif
 */
void libis_zmat_swap_index(int m, int n, dcomplex *A, int LDA, int *I)
{
  int LDB;
  dcomplex *B=NULL;
  LDB=m; B=libis_zmat_allocate(LDB,n);
  libis_zmat_copy_col_index(m,n,B,LDB,A,LDA,I);
  libis_zmat_copy(m,n,A,LDA,B,LDB);
  B=libis_zmat_free(B);
}


////////////////////////////////////////////////////////////////


// Set valid entries with column minus row equal to offset.
/**
 @if en
 @brief Set diagonal entries to a scalar.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] offset Column minus row. Zero selects the main diagonal. Out-of-range diagonals leave A unchanged.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_set_diag_z(m, n, A, LDA, a, offset);
 @endcode
 @see zmat.c
 @else
 @brief 対角要素にスカラーを設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。範囲外では A を変更しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_set_diag_z(m, n, A, LDA, a, offset);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_set_diag_z(int m, int n, dcomplex *A, int LDA, dcomplex a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    MAT(A,i,j,LDA)=a;
  }
}

/**
 @if en
 @brief Set diagonal entries to a scalar.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] offset Column minus row. Zero selects the main diagonal. Out-of-range diagonals leave A unchanged.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see zmat.c
 @else
 @brief 対角要素にスカラーを設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。範囲外では A を変更しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_set_diag_d(int m, int n, dcomplex *A, int LDA, double a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    Z_SET(MAT(A,i,j,LDA),a,0);
  }
}

// A(k,k)+=a for k=0,1,..,n-1
/**
 @if en
 @brief Add to the diagonal.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_diag_add_scalar(n, A, LDA, a);
 @endcode
 @see zmat.c
 @else
 @brief 対角要素に加算。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_diag_add_scalar(n, A, LDA, a);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_diag_add_scalar(int n, dcomplex *A, int LDA, dcomplex a)
{
  int k;
  for(k=0; k<n; k++){
    Z_ADD(MAT(A,k,k,LDA),a);
  }
}

// A(k,k)-=a for k=0,1,..,n-1
/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_diag_sub_scalar(n, A, LDA, a);
 @endcode
 @see zmat.c
 @else
 @brief 対角要素から減算。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_diag_sub_scalar(n, A, LDA, a);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_diag_sub_scalar(int n, dcomplex *A, int LDA, dcomplex a)
{
  int k;
  for(k=0; k<n; k++){
    Z_SUB(MAT(A,k,k,LDA),a);
  }
}

// B=B+A
/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `Z_ADD(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `Z_ADD(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_add(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_ADD(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

// B=B-A
/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `Z_SUB(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `Z_SUB(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_sub(int m, int n, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SUB(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

// C=A*B
/**
 @if en
 @brief Matrix product C = A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C Result storage for C.
 @param[in] LDC Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_zmat_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see zmat.c
 @else
 @brief 行列積 C = A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C 結果 C の格納先。
 @param[in] LDC 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_zmat_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_mmul_zmat_zmat(int l, int m, int n, dcomplex *C, int LDC, dcomplex *A, int LDA, dcomplex *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      Z_SET(MAT(C,i,j,LDC),0,0);
      for(k=0; k<m; k++){
	Z_ADD_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB));
      }
    }
  }
}

// C=C+A*B
/**
 @if en
 @brief For `0 <= i < l, 0 <= j < n, 0 <= k < m`, evaluate `Z_ADD_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB))`.
 @param[in] l Iteration count for i (nonnegative).
 @param[in] m Iteration count for k (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] C Accumulator of size l by n. Apply C += A B.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input matrix of size l by m.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input matrix of size m by n.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_add_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < l, 0 <= j < n, 0 <= k < m` の各添字で `Z_ADD_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB))` を実行する。
 @param[in] l i の反復数（非負）。
 @param[in] m k の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] C l 行 n 列の累積先。C += A B として更新する。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A l 行 m 列の入力行列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B m 行 n 列の入力行列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_add_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_add_mmul_zmat_zmat(int l, int m, int n, dcomplex *C, int LDC, dcomplex *A, int LDA, dcomplex *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      for(k=0; k<m; k++){
	Z_ADD_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB));
      }
    }
  }
}

// C=C-A*B
/**
 @if en
 @brief For `0 <= i < l, 0 <= j < n, 0 <= k < m`, evaluate `Z_SUB_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB))`.
 @param[in] l Iteration count for i (nonnegative).
 @param[in] m Iteration count for k (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] C Accumulator of size l by n. Apply C -= A B.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input matrix of size l by m.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input matrix of size m by n.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zmat_sub_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < l, 0 <= j < n, 0 <= k < m` の各添字で `Z_SUB_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB))` を実行する。
 @param[in] l i の反復数（非負）。
 @param[in] m k の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] C l 行 n 列の累積先。C -= A B として更新する。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A l 行 m 列の入力行列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B m 行 n 列の入力行列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zmat_sub_mmul_zmat_zmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zmat_sub_mmul_zmat_zmat(int l, int m, int n, dcomplex *C, int LDC, dcomplex *A, int LDA, dcomplex *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      for(k=0; k<m; k++){
	Z_SUB_TIMES(MAT(C,i,j,LDC),MAT(A,i,k,LDA),MAT(B,k,j,LDB));
      }
    }
  }
}

// A=A+a*x*y'
/**
 @if en
 @brief Update A in place as A ← A + a x yᴴ, using the conjugate transpose of y.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial matrix of size m by n and destination of the update.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] x Vector of length m.
 @param[in] y Vector of length n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_rank1op(m, n, A, LDA, a, x, y);
 @endcode
 @see zmat.c
 @else
 @brief y の共役転置を用いて A ← A + a x yᴴ と更新する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A m 行 n 列の初期行列。更新結果を同じ領域に格納する。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] x 長さ m のベクトル。
 @param[in] y 長さ n のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_rank1op(m, n, A, LDA, a, x, y);
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_rank1op(int m, int n, dcomplex *A, int LDA, dcomplex a, dcomplex *x, dcomplex *y)
{
  int i,j;
  dcomplex value;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET_DOT(value,y[j],x[i]);
      Z_ADD_TIMES(MAT(A,i,j,LDA),a,value);
    }
  }
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Scale by the reciprocal of the norm.
 @param[in] m Positive number of rows.
 @param[in] n Number of columns.
 @param[in,out] A Matrix whose columns are normalized in place.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_zmat_cols_normalize(m, n, A, LDA);
 @endcode
 @see libis_zvec_normalize_zvec()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in,out] A 列ごとにその場で正規化する行列。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_zmat_cols_normalize(m, n, A, LDA);
 @endcode
 @see libis_zvec_normalize_zvec()
 @endif
 */
void libis_zmat_cols_normalize(int m, int n, dcomplex *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_zvec_normalize_zvec(m,&COL(A,j,LDA),&COL(A,j,LDA));
  }
}

/**
 @if en
 @brief Normalize direction and sign.
 @param[in] m Positive number of rows.
 @param[in] n Number of columns.
 @param[in,out] A Matrix whose columns are normalized in place.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_zmat_cols_normalize_sgn(m, n, A, LDA);
 @endcode
 @see libis_zvec_normalize_sgn_zvec()
 @else
 @brief 方向と符号を正規化。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in,out] A 列ごとにその場で正規化する行列。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_zmat_cols_normalize_sgn(m, n, A, LDA);
 @endcode
 @see libis_zvec_normalize_sgn_zvec()
 @endif
 */
void libis_zmat_cols_normalize_sgn(int m, int n, dcomplex *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_zvec_normalize_sgn_zvec(m,&COL(A,j,LDA),&COL(A,j,LDA));
  }
}


/////////////////////////////////////////

// x[j]=max(abs(A[:,j]-B[:,j])) for 0 <= j < n
/**
 @if en
 @brief Maximum distance between corresponding columns.
 @param[out] x Output vector of length n.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_dmax_abs_sub_zvec_zvec()
 @else
 @brief 対応する列間の最大ノルム距離。
 @param[out] x 長さ n の出力ベクトル。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_dmax_abs_sub_zvec_zvec()
 @endif
 */
void libis_zmat_cols_max_abs_sub(double *x, int m, int n, dcomplex *A, int LDA, dcomplex *B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    x[j]=libis_dmax_abs_sub_zvec_zvec(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/////////////////////////////////////////


// y[j]=max(abs(A[:,j]-x)) for 0 <= j < n
/**
 @if en
 @brief Maximum distance from x per column.
 @param[out] y Result storage for y.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_cols_max_abs_sub_zvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_dmax_abs_sub_zvec_zvec()
 @else
 @brief 各列と x の最大ノルム距離。
 @param[out] y 結果 y の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_cols_max_abs_sub_zvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_dmax_abs_sub_zvec_zvec()
 @endif
 */
void libis_zmat_cols_max_abs_sub_zvec(double *y, int m, int n, dcomplex *A, int LDA, dcomplex *x)
{
  int j;
  for(j=0; j<n; j++){
    y[j]=libis_dmax_abs_sub_zvec_zvec(m,&COL(A,j,LDA),x);
  }
}

/////////////////////////////////////////

// Convert A to a matrix of strings in B.
/**
 @if en
 @brief Format matrix entries. Unknown formats use g and negative precisions use 6.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] format One of a, e, f, g or their uppercase forms. Other characters select g.
 @param[in] digits Formatting precision. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_zmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 行列要素を文字列化する。未対応の書式は g、負の桁数は 6 とする。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] format a、e、f、g またはその大文字。その他の文字は g とする。
 @param[in] digits 表示精度。負の値なら 6 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_zmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_zmat_get_s(int m, int n, char **B, int LDB, dcomplex *A, int LDA, char format, int digits)
{
  char f[1024];
  int i,j;
  if(!format || !strchr("aAeEfFgG",format)) format='g';
  if(digits<0) digits=6;
  LIBIS_FORMAT(f,"%%-.%d%c%%+.%d%ci",digits,format,digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,i,j,LDB)=libis_char_renew_sprintf(MAT(B,i,j,LDB),NULL,f,Z_R(MAT(A,i,j,LDA)),Z_I(MAT(A,i,j,LDA)));
    }
  }
}

/////////////////////////////////////////

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] name Display label.
 @param[in] format One of a, e, f, g or their uppercase forms. Other characters select g.
 @param[in] digits Formatting precision. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_zmat_get_s(), libis_smat_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format a、e、f、g またはその大文字。その他の文字は g とする。
 @param[in] digits 表示精度。負の値なら 6 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_zmat_get_s(), libis_smat_print(), libis_svec_free()
 @endif
 */
void libis_zmat_print(int m, int n, dcomplex *A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(libis_count(m,n));
  libis_zmat_get_s(m,n,s,m,A,LDA,format,digits);
  libis_smat_print(m,n,s,m,name);
  s=libis_svec_free(libis_count(m,n),s);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Write zero-based row and column indices followed by the real and imaginary parts, one entry per line in column-major order.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_zmat_save(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see zmat.c
 @else
 @brief 列優先順に 1 行 1 要素で、0 始まりの行番号、列番号、実部、虚部を書き出す。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_zmat_save(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see zmat.c
 @endif
 */
void libis_zmat_save(int m, int n, dcomplex *A, int LDA, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
   // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){
    fprintf(stderr,"Cannot open file: %s\n",fname);
    LIBIS_FAIL();
  }
  // loop
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(fprintf(fid,"%d\t%d\t%+.20e\t%+.20e\n",i,j,MAT(A,i,j,LDA).r,MAT(A,i,j,LDA).i)<0){ LIBIS_FAIL(); }
    }
  }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
  fprintf(stderr,"saved: %s\n",fname);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Save binary data.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_zmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @else
 @brief バイナリ形式で保存。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_zmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_zmat_bin_save(int m, int n, dcomplex *A, int LDA, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'z',1,m,n,A,LDA)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] m Dimension read from file.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_zmat_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL. Pass distinct dimension pointers. The result has leading dimension m.
 @code{.c}
 dcomplex * result = libis_zmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_zmat_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。 寸法の格納先は別々に渡す。結果の列間隔は m。
 @code{.c}
 dcomplex * result = libis_zmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
dcomplex *libis_zmat_bin_load(int *m, int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  void *out;
  if(libis_binary_load(path,'z',1,m,n,&out)==2) LIBIS_FAIL();
  return out;
}

//EOF
