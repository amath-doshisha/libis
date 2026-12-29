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

// B+=A
/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)+=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 imat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)+=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 imat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_add(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)+=MAT(A,i,j,LDA);
    }
  }
}

// B+=a
/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)+=a`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 imat_add_scalar(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)+=a` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 imat_add_scalar(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_add_scalar(int m, int n, int *B, int LDB, int a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)+=a;
    }
  }
}

// B-=A
/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)-=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 imat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)-=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 imat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_sub(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)-=MAT(A,i,j,LDA);
    }
  }
}

// B*=a
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)*=a`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. No MPFR rounding mode is set here.
 @code{.c}
 imat_scale(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)*=a` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 imat_scale(m, n, B, LDB, a);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_scale(int m, int n, int *B, int LDB, int a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)*=a;
    }
  }
}


///////////////////////////////////////

/**
 @if en
 @brief Allocate element storage.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with imat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `libis_checked_storage(m,n,sizeof(int))`.
 @code{.c}
 int* result = imat_allocate(m, n);
 @endcode
 @see imat.c
 @else
 @brief 要素領域を確保。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、imat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `libis_checked_storage(m,n,sizeof(int))`。
 @code{.c}
 int* result = imat_allocate(m, n);
 @endcode
 @see imat.c
 @endif
 */
int* imat_allocate(int m, int n)
{
  return libis_checked_storage(m,n,sizeof(int));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `A=NULL`.
 @code{.c}
 int* result = imat_free(A);
 @endcode
 @see imat.c
 @else
 @brief 確保した領域を解放。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `A=NULL`。
 @code{.c}
 int* result = imat_free(A);
 @endcode
 @see imat.c
 @endif
 */
int* imat_free(int *A)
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
 imat_zeros(m, n, A, LDA);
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
 imat_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_zeros(int m, int n, int *A, int LDA)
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
 imat_ones(m, n, A, LDA);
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
 imat_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_ones(int m, int n, int *A, int LDA)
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
 imat_set(m, n, A, LDA, a);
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
 imat_set(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @endif
 */
void imat_set(int m, int n, int *A, int LDA, int a)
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
 imat_eye(m, n, A, LDA);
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
 imat_eye(m, n, A, LDA);
 @endcode
 @see imat.c
 @endif
 */
void imat_eye(int m, int n, int *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j) MAT(A,i,j,LDA)=1;
      else  MAT(A,i,j,LDA)=0;
    }
  }
}

// A=rand(m,n)*a+b
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=(int)genrand_int31()*a+b`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow genrand_int31().
 @code{.c}
 imat_rand(m, n, A, LDA, a, b);
 @endcode
 @see genrand_int31()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=(int)genrand_int31()*a+b` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは genrand_int31() に従う。
 @code{.c}
 imat_rand(m, n, A, LDA, a, b);
 @endcode
 @see genrand_int31()
 @endif
 */
void imat_rand(int m, int n, int *A, int LDA, int a, int b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=(int)genrand_int31()*a+b;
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
 imat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see ivec_copy()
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
 imat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see ivec_copy()
 @endif
 */
void imat_copy(int m, int n, int *B, int LDB, int *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    ivec_copy(m,&COL(B,j,LDB),&COL(A,j,LDA));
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
 imat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see ivec_copy()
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
 imat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see ivec_copy()
 @endif
 */
void imat_copy_col_index(int m, int n, int *B, int LDB, int *A, int LDA, int *I)
{
  int j;
  for(j=0; j<n; j++){
    ivec_copy(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
  }
}

///////////////////////////////////////////////////////////////////////

// A(:,j) <-> A(:,I[j]) for 0<=j<n
/**
 @if en
 @brief Permute entries using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 imat_swap_index(m, n, A, LDA, I);
 @endcode
 @see imat_allocate(), imat_copy_col_index(), imat_copy(), imat_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 imat_swap_index(m, n, A, LDA, I);
 @endcode
 @see imat_allocate(), imat_copy_col_index(), imat_copy(), imat_free()
 @endif
 */
void imat_swap_index(int m, int n, int *A, int LDA, int *I)
{
  int LDB;
  int *B=NULL;
  LDB=m; B=imat_allocate(LDB,n);
  imat_copy_col_index(m,n,B,LDB,A,LDA,I);
  imat_copy(m,n,A,LDA,B,LDB);
  B=imat_free(B);
}


///////////////////////////////////////////////////////////////////////

// A(:,k) <-> A(:,l)
/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 imat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see ivec_swap()
 @else
 @brief 対応する各要素を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 imat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see ivec_swap()
 @endif
 */
void imat_swap_columns(int m, int n, int *A, int LDA, int k, int l)
{
  if(k<n && l<n && k!=l){
    ivec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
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
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. No return value.
 @code{.c}
 imat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see imat.c
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 imat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see imat.c
 @endif
 */
void imat_swap_rows(int m, int n, int *A, int LDA, int k, int l)
{
  int j,a;
  if(k<m && l<m){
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
 @param[in] i Zero-based index.
 @param[in] value Input value.
 @return Count matches in a row (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Return expressions include `count`.
 @code{.c}
 int result = imat_row_count_if(m, n, A, LDA, i, value);
 @endcode
 @see imat.c
 @else
 @brief 行内の一致数。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] i 0 始まりの添字。
 @param[in] value 入力 value。
 @return 行内の一致数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り式の例は `count`。
 @code{.c}
 int result = imat_row_count_if(m, n, A, LDA, i, value);
 @endcode
 @see imat.c
 @endif
 */
int imat_row_count_if(int m, int n, int *A, int LDA, int i, int value)
{
  int j,count=0;
  if(i<m){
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
 @param[in] j Second zero-based index.
 @param[in] value Input value.
 @return Count matches in a column (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Return expressions include `count`.
 @code{.c}
 int result = imat_column_count_if(m, n, A, LDA, j, value);
 @endcode
 @see imat.c
 @else
 @brief 列内の一致数。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] j 第2添字（0 始まり）。
 @param[in] value 入力 value。
 @return 列内の一致数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り式の例は `count`。
 @code{.c}
 int result = imat_column_count_if(m, n, A, LDA, j, value);
 @endcode
 @see imat.c
 @endif
 */
int imat_column_count_if(int m, int n, int *A, int LDA, int j, int value)
{
  int i,count=0;
  if(j<n){
    for(i=0; i<m; i++){
      if(MAT(A,i,j,LDA)==value) count++;
    }
  }
  return count;
}

//////////////////////////////////////

// y=char(x)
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
 imat_get_s(m, n, B, LDB, A, LDA);
 @endcode
 @see char_renew_sprintf()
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
 imat_get_s(m, n, B, LDB, A, LDA);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void imat_get_s(int m, int n, char **B, int LDB, int *A, int LDA)
{
  int i,j;
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,i,j,LDB)=char_renew_sprintf(MAT(B,i,j,LDB),NULL,"%d",MAT(A,i,j,LDA));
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
 imat_print(m, n, A, LDA, name);
 @endcode
 @see svec_allocate(), imat_get_s(), smat_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 imat_print(m, n, A, LDA, name);
 @endcode
 @see svec_allocate(), imat_get_s(), smat_print(), svec_free()
 @endif
 */
void imat_print(int m, int n, int *A, int LDA, char *name)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }  
  s=svec_allocate(m*n);
  imat_get_s(m,n,s,m,A,LDA);
  smat_print(m,n,s,m,name);
  s=svec_free(m*n,s);
}

/**
 @if en
 @brief Save text data.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 imat_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see imat.c
 @else
 @brief テキスト形式で保存。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 imat_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see imat.c
 @endif
 */
void imat_save(int m, int n, int *A, int LDA, char* fmt, ...)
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
    ERROR_EXIT("Cant't open file: %s\n",fname);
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
  fclose(fid);
  fprintf(stderr,"saved: %s\n",fname);
}

/**
 @if en
 @brief Allocate and read integer data.
 @param[out] pm Dimension read from file.
 @param[out] pn Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with imat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Failure path: LIBIS_FAIL. Return expressions include `A`.
 @code{.c}
 int* result = imat_load_allocate(pm, pn, "%s", "data.bin");
 @endcode
 @see imat_allocate()
 @else
 @brief 領域を確保して整数データを読込。
 @param[out] pm ファイルから読み込んだ寸法。
 @param[out] pn ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、imat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `A`。
 @code{.c}
 int* result = imat_load_allocate(pm, pn, "%s", "data.bin");
 @endcode
 @see imat_allocate()
 @endif
 */
int* imat_load_allocate(int *pm, int *pn, char* fmt, ...)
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
    ERROR_EXIT("Cant't open file: %s\n",fname);
  }
  // get size
  if(fscanf(fid,"%d%d",&m,&n)!=2 || m<0 || n<0 || (n && m>INT_MAX/n)){
    fclose(fid);
    ERROR_EXIT("Invalid matrix dimensions: %s\n",fname);
  }
  // allocate
  LDA=m; A=imat_allocate(LDA,n);
  if(!A && m && n){
    fclose(fid);
    ERROR_EXIT("Cannot allocate matrix: %s\n",fname);
  }
  // loop
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(fscanf(fid,"%d",&MAT(A,i,j,LDA))!=1){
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
