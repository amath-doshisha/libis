/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<limits.h>
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_imat.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_svec.h"
#include"mt19937ar.h"

#include "libis_storage.h"
#include <ctype.h>
#include <errno.h>

static int read_integer(FILE *file,int *out)
{
  char token[64],*end;
  long v;
  int next;
  if(fscanf(file,"%63s",token)!=1) return 0;
  next=fgetc(file);
  if(next!=EOF && !isspace(next)) return 0;
  errno=0;
  v=strtol(token,&end,10);
  if(errno || end==token || *end || v<INT_MIN || v>INT_MAX) return 0;
  *out=(int)v;
  return 1;
}
static int clamp_integer(long long value)
{
  return value>INT_MAX ? INT_MAX : value<INT_MIN ? INT_MIN : (int)value;
}

/**
 @if en
 @brief Compute B + A for each entry using long long arithmetic, then clamp the result to the int range.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 要素ごとに B + A を long long で計算し、結果を int の範囲に制限して格納する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_add(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=clamp_integer((long long)MAT(B,i,j,LDB)+MAT(A,i,j,LDA));
    }
  }
}

// B+=a
/**
 @if en
 @brief Compute B + a for each entry using long long arithmetic, then clamp the result to the int range.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_add_scalar(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @else
 @brief 要素ごとに B + a を long long で計算し、結果を int の範囲に制限して格納する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_add_scalar(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_add_scalar(int m, int n, int *B, int LDB, int a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=clamp_integer((long long)MAT(B,i,j,LDB)+a);
    }
  }
}

// B-=A
/**
 @if en
 @brief Compute B − A for each entry using long long arithmetic, then clamp the result to the int range.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 要素ごとに B − A を long long で計算し、結果を int の範囲に制限して格納する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_sub(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=clamp_integer((long long)MAT(B,i,j,LDB)-MAT(A,i,j,LDA));
    }
  }
}

// B*=a
/**
 @if en
 @brief Compute B × a for each entry using long long arithmetic, then clamp the result to the int range.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_scale(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @else
 @brief 要素ごとに B × a を long long で計算し、結果を int の範囲に制限して格納する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_scale(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_scale(int m, int n, int *B, int LDB, int a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=clamp_integer((long long)MAT(B,i,j,LDB)*a);
    }
  }
}


///////////////////////////////////////

/**
 @if en
 @brief Allocate element storage.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @return Owned storage. Check for NULL and release with libis_imat_free().
 @details Entries are uninitialized. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 int* result = libis_imat_allocate(m, n);
 @endcode
 @see imat.c
 @else
 @brief 要素領域を確保。
 @param[in] m 行数。
 @param[in] n 列数。
 @return 呼出側所有。NULL を確認し、libis_imat_free() で解放する。
 @details 要素は未初期化。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int* result = libis_imat_allocate(m, n);
 @endcode
 @see imat.c
 @endif
 */
int* libis_imat_allocate(int m, int n)
{
  return libis_checked_storage(m,n,sizeof(int));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation or NULL. Assign the return value to the caller’s pointer to clear it.
 @code{.c}
 int* result = libis_imat_free(A);
 @endcode
 @see imat.c
 @else
 @brief 確保した領域を解放。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保した領域または NULL を渡す。呼出側のポインタを NULL にするには戻り値を代入する。
 @code{.c}
 int* result = libis_imat_free(A);
 @endcode
 @see imat.c
 @endif
 */
int* libis_imat_free(int *A)
{
  if(A==NULL) return NULL;
  free(A);
  return A=NULL;
}


// A=zeros(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=0`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=0` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_set_zeros(int m, int n, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=0;
    }
  }
}

// A=ones(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=1`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=1` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_set_ones(int m, int n, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=1;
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 libis_imat_set_all_i(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=a` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_imat_set_all_i(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_imat_set_all_i(int m, int n, int *A, int LDA, int a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=a;
    }
  }
}

// A=eye(m,n)
/**
 @if en
 @brief Set the identity pattern.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_set_eye(m, n, A, LDA);
 @endcode
 @see imat.c
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_set_eye(m, n, A, LDA);
 @endcode
 @see imat.c
 @endif
 */
void libis_imat_set_eye(int m, int n, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j) MAT(A,i,j,LDA)=1;
      else  MAT(A,i,j,LDA)=0;
    }
  }
}

// Clamp each 31-bit draw times a plus b to the int range.
/**
 @if en
 @brief Compute libis_genrand_int31() × a + b for each entry using long long arithmetic, then clamp the result to the int range.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] b Shared across iterations.
 @details Use a new nonnegative 31-bit draw for each entry. Use column-major storage with stride LDA. No return value.
 @code{.c}
 libis_imat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_genrand_int31()
 @else
 @brief 要素ごとに libis_genrand_int31() × a + b を long long で計算し、結果を int の範囲に制限して格納する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] b 全反復で共通の入力。
 @details 要素ごとに新しい非負の 31 ビット乱数を使う。列間隔 LDA の列優先格納を使う。戻り値なし。
 @code{.c}
 libis_imat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_genrand_int31()
 @endif
 */
void libis_imat_set_rand(int m, int n, int *A, int LDA, int a, int b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=clamp_integer((long long)libis_genrand_int31()*a+b);
    }
  }
}

///////////////////////////////////////////////////////////////////////

// B=A
/**
 @if en
 @brief Copy entries from the source.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_copy()
 @else
 @brief 入力から各要素をコピー。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_copy()
 @endif
 */
void libis_imat_copy(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_ivec_copy(m,&COL(B,j,LDB),&COL(A,j,LDA));
  }
}

///////////////////////////////////////////////////////////////////////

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_ivec_copy()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_ivec_copy()
 @endif
 */
void libis_imat_copy_col_index(int m, int n, int *B, int LDB, int *A, int LDA, int *I)
{
  int j;
  for(j=0; j<n; j++){
    libis_ivec_copy(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
  }
}

///////////////////////////////////////////////////////////////////////

// New column j takes original column I[j] for 0 <= j < n.
/**
 @if en
 @brief Permute entries using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Permutation of 0 through n−1. Output column j takes input column I[j].
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_imat_allocate(), libis_imat_copy_col_index(), libis_imat_copy(), libis_imat_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 から n−1 までの置換。出力の列 j に入力の列 I[j] を移す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_imat_allocate(), libis_imat_copy_col_index(), libis_imat_copy(), libis_imat_free()
 @endif
 */
void libis_imat_swap_index(int m, int n, int *A, int LDA, int *I)
{
  int LDB;
  int *B=NULL;
  LDB=m; B=libis_imat_allocate(LDB,n);
  libis_imat_copy_col_index(m,n,B,LDB,A,LDA,I);
  libis_imat_copy(m,n,A,LDA,B,LDB);
  B=libis_imat_free(B);
}


///////////////////////////////////////////////////////////////////////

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_ivec_swap()
 @else
 @brief 列 k と l を交換する。範囲外の添字なら A を変更しない。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の列番号（0 始まり）。
 @param[in] l 二つ目の列番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_ivec_swap()
 @endif
 */
void libis_imat_swap_columns(int m, int n, int *A, int LDA, int k, int l)
{
  if(k>=0 && l>=0 && k<n && l<n && k!=l){
    libis_ivec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see imat.c
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の行番号（0 始まり）。
 @param[in] l 二つ目の行番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see imat.c
 @endif
 */
void libis_imat_swap_rows(int m, int n, int *A, int LDA, int k, int l)
{
  int j,a;
  if(k>=0 && l>=0 && k<m && l<m){
    for(j=0; j<n; j++){
      a=MAT(A,k,j,LDA);
      MAT(A,k,j,LDA)=MAT(A,l,j,LDA);
      MAT(A,l,j,LDA)=a;
    }
  }
}

//////////////////////////////////////

/**
 @if en
 @brief Count matches in a row.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] i Zero-based row index. Out-of-range indices give zero.
 @param[in] value Input value.
 @return Count matches in a row (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_imat_row_count_if(m, n, A, LDA, i, value);
 @endcode
 @see imat.c
 @else
 @brief 行内の一致数。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] i 0 始まりの行番号。範囲外なら 0 を返す。
 @param[in] value 入力 value。
 @return 行内の一致数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_imat_row_count_if(m, n, A, LDA, i, value);
 @endcode
 @see imat.c
 @endif
 */
int libis_imat_row_count_if(int m, int n, int *A, int LDA, int i, int value)
{
  int j,count=0;
  if(i>=0 && i<m){
    for(j=0; j<n; j++){
      if(MAT(A,i,j,LDA)==value) count++;
    }
  }
  return count;
}

/**
 @if en
 @brief Count matches in a column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] j Zero-based column index. Out-of-range indices give zero.
 @param[in] value Input value.
 @return Count matches in a column (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_imat_column_count_if(m, n, A, LDA, j, value);
 @endcode
 @see imat.c
 @else
 @brief 列内の一致数。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] j 0 始まりの列番号。範囲外なら 0 を返す。
 @param[in] value 入力 value。
 @return 列内の一致数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_imat_column_count_if(m, n, A, LDA, j, value);
 @endcode
 @see imat.c
 @endif
 */
int libis_imat_column_count_if(int m, int n, int *A, int LDA, int j, int value)
{
  int i,count=0;
  if(j>=0 && j<n){
    for(i=0; i<m; i++){
      if(MAT(A,i,j,LDA)==value) count++;
    }
  }
  return count;
}

//////////////////////////////////////

// Convert A to a matrix of strings in B.
/**
 @if en
 @brief Format entries as strings.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_imat_get_s(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_imat_get_s(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_imat_get_s(int m, int n, char **B, int LDB, int *A, int LDA)
{
  int i,j;
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,i,j,LDB)=libis_char_renew_sprintf(MAT(B,i,j,LDB),NULL,"%d",MAT(A,i,j,LDA));
    }
  }
}

//////////////////////////////////////

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] name Display label.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_imat_print(m, n, A, LDA, name);
 @endcode
 @see libis_svec_allocate(), libis_imat_get_s(), libis_smat_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_imat_print(m, n, A, LDA, name);
 @endcode
 @see libis_svec_allocate(), libis_imat_get_s(), libis_smat_print(), libis_svec_free()
 @endif
 */
void libis_imat_print(int m, int n, int *A, int LDA, char *name)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }  
  s=libis_svec_allocate(libis_count(m,n));
  libis_imat_get_s(m,n,s,m,A,LDA);
  libis_smat_print(m,n,s,m,name);
  s=libis_svec_free(libis_count(m,n),s);
}

/**
 @if en
 @brief Write dimensions m and n followed by m rows of n decimal integers.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_imat_save(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see imat.c
 @else
 @brief 行数 m と列数 n の後に、各行 n 個の 10 進整数を m 行書き出す。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_imat_save(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see imat.c
 @endif
 */
void libis_imat_save(int m, int n, int *A, int LDA, char* fmt, ...)
{
  int i,j;
  char fname[100000];
  va_list argp;
  FILE *fid;
   // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){
    ERROR_EXIT("Cannot open file: %s\n",fname);
  }
  // loop
  fprintf(fid,"%d %d\n",m,n);
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(j!=0) fprintf(fid," ");
      fprintf(fid,"%d",MAT(A,i,j,LDA));
    }
    fprintf(fid,"\n");
  }
  // close
  if(ferror(fid) || fclose(fid)!=0){ LIBIS_FAIL(); }
  fprintf(stderr,"saved: %s\n",fname);
}

/**
 @if en
 @brief Read nonnegative dimensions followed by row data from libis_imat_save(). Store the result in column-major order with stride m.
 @param[out] pm Dimension read from file.
 @param[out] pn Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_imat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Failure path: LIBIS_FAIL.
 @code{.c}
 int* result = libis_imat_load_allocate(pm, pn, "%s", "matrix.txt");
 @endcode
 @see libis_imat_allocate()
 @else
 @brief libis_imat_save() の非負の行数、列数と行ごとの値を読み、列間隔 m の列優先順で格納する。
 @param[out] pm ファイルから読み込んだ寸法。
 @param[out] pn ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_imat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int* result = libis_imat_load_allocate(pm, pn, "%s", "matrix.txt");
 @endcode
 @see libis_imat_allocate()
 @endif
 */
int* libis_imat_load_allocate(int *pm, int *pn, char* fmt, ...)
{
  int i,j;
  char fname[100000];
  va_list argp;
  FILE *fid;
  int m,n,*A,LDA;
   // file name
  va_start(argp,fmt);
  int len=vsnprintf(fname,sizeof(fname),fmt,argp);
  va_end(argp);
  if(len<0 || (size_t)len>=sizeof(fname)){ ERROR_EXIT("Invalid file name format: %s\n",fmt); }
  // open file
  if((fid=fopen(fname,"r"))==0){
    ERROR_EXIT("Cannot open file: %s\n",fname);
  }
  // get size
  if(!read_integer(fid,&m) || !read_integer(fid,&n) || m<0 || n<0 || (n && m>INT_MAX/n)){
    fclose(fid);
    ERROR_EXIT("Invalid matrix dimensions: %s\n",fname);
  }
  // allocate
  LDA=m; A=libis_imat_allocate(LDA,n);
  if(!A && m && n){
    fclose(fid);
    ERROR_EXIT("Cannot allocate matrix: %s\n",fname);
  }
  // loop
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(!read_integer(fid,&MAT(A,i,j,LDA))){
        free(A);
        fclose(fid);
        ERROR_EXIT("Invalid matrix element: %s\n",fname);
      }
    }
  }
  // close
  fclose(fid);
  fprintf(stderr,"loaded: %s\n",fname);
  // done
  (*pm)=m;
  (*pn)=n;
  return A;
}

//EOF
