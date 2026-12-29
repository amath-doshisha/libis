/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_svec.h"
#include"is_dcomplex.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_rmat.h"
#include"is_zmat.h"
#include"is_dmat.h"
#include"is_cvec.h"
#include"is_csolve.h"
#include"is_func.h"

#include "libis_storage.h"

/**
 @file  cmat.c
 @brief 多倍長精度複素数型cmultiの行列に関する関数の定義
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
 */

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name cmulti型の行列の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with cmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `cvec_allocate(libis_count(LDA,n))`.
 @code{.c}
 cmulti ** result = cmat_allocate(LDA, n);
 @endcode
 @see cmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、cmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `cvec_allocate(libis_count(LDA,n))`。
 @code{.c}
 cmulti ** result = cmat_allocate(LDA, n);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **cmat_allocate(int LDA, int n)
{
  return cvec_allocate(libis_count(LDA,n));
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. Check for NULL and release with cmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `cvec_allocate_prec(libis_count(LDA,n),prec)`.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 cmulti ** result = cmat_allocate_prec(LDA, n, prec);
 @endcode
 @see cmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。NULL を確認し、cmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `cvec_allocate_prec(libis_count(LDA,n),prec)`。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 cmulti ** result = cmat_allocate_prec(LDA, n, prec);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **cmat_allocate_prec(int LDA, int n, int prec)
{
  return cvec_allocate_prec(libis_count(LDA,n),prec);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] B Input B.
 @return Owned storage. Check for NULL and release with cmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `cvec_allocate_clone_cvec(libis_count(LDB,n),B)`.
 @code{.c}
 cmulti ** result = cmat_allocate_clone(LDB, n, B);
 @endcode
 @see cmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] B 入力 B。
 @return 呼出側所有。NULL を確認し、cmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `cvec_allocate_clone_cvec(libis_count(LDB,n),B)`。
 @code{.c}
 cmulti ** result = cmat_allocate_clone(LDB, n, B);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **cmat_allocate_clone(int LDB, int n, cmulti **B)
{
  return cvec_allocate_clone_cvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] B Input B.
 @return Owned storage. Check for NULL and release with cmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `cvec_allocate_clone_rvec(libis_count(LDB,n),B)`.
 @code{.c}
 cmulti ** result = cmat_allocate_clone_r(LDB, n, B);
 @endcode
 @see cmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] B 入力 B。
 @return 呼出側所有。NULL を確認し、cmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `cvec_allocate_clone_rvec(libis_count(LDB,n),B)`。
 @code{.c}
 cmulti ** result = cmat_allocate_clone_r(LDB, n, B);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **cmat_allocate_clone_r(int LDB, int n, rmulti **B)
{
  return cvec_allocate_clone_rvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Release the allocation.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `A=NULL`.
 @code{.c}
 cmulti ** result = cmat_free(LDA, n, A);
 @endcode
 @see cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `A=NULL`。
 @code{.c}
 cmulti ** result = cmat_free(LDA, n, A);
 @endcode
 @see cmfree()
 @endif
 */
cmulti **cmat_free(int LDA, int n, cmulti **A)
{
  int i,j;
  if(A==NULL) return NULL;
  for(j=0; j<n; j++){
    for(i=0; i<LDA; i++){
      MAT(A,i,j,LDA)=cmfree(MAT(A,i,j,LDA));
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cround(MAT(A,i,j,LDA),prec)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cround().
 @code{.c}
 cmat_round(m, n, A, LDA, prec);
 @endcode
 @see cround()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cround(MAT(A,i,j,LDA),prec)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cround() に従う。
 @code{.c}
 cmat_round(m, n, A, LDA, prec);
 @endcode
 @see cround()
 @endif
 */
void cmat_round(int m, int n, cmulti **A, int LDA, int prec)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cround(MAT(A,i,j,LDA),prec);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_c()
 @endif
 */
void cmat_clone(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cclone_r().
 @code{.c}
 cmat_clone_r(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_r()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cclone_r() に従う。
 @code{.c}
 cmat_clone_r(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_r()
 @endif
 */
void cmat_clone_r(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cclone_c(). A is m by n and B is n by m.
 @code{.c}
 cmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cclone_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 cmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see cclone_c()
 @endif
 */
void cmat_clone_t(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see cvec_swap()
 @else
 @brief 対応する各要素を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see cvec_swap()
 @endif
 */
void cmat_swap(int m, int n, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    cvec_swap(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Format entries as strings.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 cmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 cmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see char_renew()
 @endif
 */
void cmat_get_s(int m, int n, char **B, int LDB, cmulti **A, int LDA, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  LIBIS_FORMAT(f,"%%-.%dR%c%%+.%dR%ci",digits,format,digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,C_R(MAT(A,i,j,LDA)),C_I(MAT(A,i,j,LDA)));
      MAT(B,i,j,LDB)=char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}


/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の行列のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=cget_prec(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cget_prec().
 @code{.c}
 cmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see cget_prec()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=cget_prec(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cget_prec() に従う。
 @code{.c}
 cmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see cget_prec()
 @endif
 */
void cmat_get_prec(int m, int n, int *P, int LDP, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=cget_prec(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @return Largest significand precision in bits (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = cmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see cget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 仮数精度の最大値（ビット）（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = cmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see cget_prec()
 @endif
 */
int cmat_get_prec_max(int m, int n, cmulti **A, int LDA)
{
  int value,p,i=0,j=0;
  value=cget_prec(MAT(A,i,j,LDA));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=cget_prec(MAT(A,i,j,LDA));
      if(p>=value){ value=p; }
    }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=cget_exp(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cget_exp().
 @code{.c}
 cmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see cget_exp()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=cget_exp(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cget_exp() に従う。
 @code{.c}
 cmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see cget_exp()
 @endif
 */
void cmat_get_exp(int m, int n, int *P, int LDP, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=cget_exp(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Largest element exponent.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @return Largest element exponent (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = cmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see cget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 要素の指数の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = cmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see cget_exp()
 @endif
 */
int cmat_get_exp_max(int m, int n, cmulti **A, int LDA)
{
  int value,p,i=0,j=0;
  value=cget_exp(MAT(A,i,j,LDA));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=cget_exp(MAT(A,i,j,LDA));
      if(p>=value){ value=p; }
    }
  }
  return value;
}

/**
 @if en
 @brief Test all entries using the scalar number predicate.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @return Test all entries using the scalar number predicate (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cmat_is_number(m, n, A, LDA);
 @endcode
 @see cis_number()
 @else
 @brief 全要素の数値判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cmat_is_number(m, n, A, LDA);
 @endcode
 @see cis_number()
 @endif
 */
int cmat_is_number(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!cis_number(MAT(A,i,j,LDA))){ return 0; }
    }
  }
  return 1;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = cmat_has_nan(m, n, A, LDA);
 @endcode
 @see cis_nan()
 @else
 @brief NaN を検出。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = cmat_has_nan(m, n, A, LDA);
 @endcode
 @see cis_nan()
 @endif
 */
int cmat_has_nan(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(cis_nan(MAT(A,i,j,LDA))){ return 1; }
    }
  }
  return 0;
}

/**
 @if en
 @brief Check real-valued entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @return Check real-valued entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cmat_is_real(m, n, A, LDA);
 @endcode
 @see cis_real()
 @else
 @brief 実数値の判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 実数値の判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cmat_is_real(m, n, A, LDA);
 @endcode
 @see cis_real()
 @endif
 */
int cmat_is_real(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!cis_real(MAT(A,i,j,LDA))){ return 0; }
    }
  }
  return 1;
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の行列の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), cmat_get_s(), smat_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), cmat_get_s(), smat_print(), svec_free()
 @endif
 */
void cmat_print(int m, int n, cmulti **A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(m*n);
  cmat_get_s(m,n,s,m,A,LDA,format,digits);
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
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cmat_save(m, n, A, LDA, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief テキスト形式で保存。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmat_save(m, n, A, LDA, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void cmat_save(int m, int n, cmulti **A, int LDA, int digits, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  char gmpfmt[128];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);//printf("fname=%s\n",fname);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%d\t%%d\t%%.%dRe\t%%.%dRe\n",digits,digits);//printf("gmpfmt=%s\n",gmpfmt);
  if(A!=NULL){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	if(mpfr_fprintf(fid,gmpfmt,i,j,C_R(MAT(A,i,j,LDA)),C_I(MAT(A,i,j,LDA)))<0){ ERROR_AT; LIBIS_FAIL(); }
      }
    }
  }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Read text data into existing storage.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cmat_load(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see cset_s()
 @else
 @brief 既存領域へテキストデータを読込。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmat_load(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see cset_s()
 @endif
 */
void cmat_load(int m, int n, cmulti **A, int LDA, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  char str[100000];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"r"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // real
  for(j=0;j<n;j++){
    for(i=0;i<m;i++){
      if(fgets(str,100000,fid)==NULL){ ERROR_AT; LIBIS_FAIL(); }
      cset_s(MAT(A,i,j,LDA),str);
    }
  }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Save binary data.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cmat_bin_save(m, n, A, LDA, "%s", "data.bin");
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void cmat_bin_save(int m, int n, cmulti **A, int LDA, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'c',1,m,n,A,LDA)) LIBIS_FAIL();
}


/**
 @if en
 @brief Allocate and load binary data.
 @param[out] m Dimension read from file.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with cmat_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 cmulti ** result = cmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、cmat_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 cmulti ** result = cmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
cmulti **cmat_bin_load(int *m, int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  void *out;
  if(libis_binary_load(path,'c',1,m,n,&out)==2) LIBIS_FAIL();
  return out;
}

/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の行列の値の設定に関する関数 */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_nan(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_nan().
 @code{.c}
 cmat_set_nan(m, n, A, LDA);
 @endcode
 @see cset_nan()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_nan(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_nan() に従う。
 @code{.c}
 cmat_set_nan(m, n, A, LDA);
 @endcode
 @see cset_nan()
 @endif
 */
void cmat_set_nan(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_nan(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_z()
 @endif
 */
void cmat_set_z(int m, int n, cmulti **B, int LDB, const dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_d()
 @endif
 */
void cmat_set_d(int m, int n, cmulti **B, int LDB, const double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] Ar Input array indexed in the expression.
 @param[in] LDAr Physical extent used in the offset below, in elements.
 @param[in] Ai Input array indexed in the expression.
 @param[in] LDAi Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_dd().
 @code{.c}
 cmat_set_dd(m, n, B, LDB, Ar, LDAr, Ai, LDAi);
 @endcode
 @see cset_dd()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Ar 式中の添字で参照する入力配列。
 @param[in] LDAr 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Ai 式中の添字で参照する入力配列。
 @param[in] LDAi 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_dd() に従う。
 @code{.c}
 cmat_set_dd(m, n, B, LDB, Ar, LDAr, Ai, LDAi);
 @endcode
 @see cset_dd()
 @endif
 */
void cmat_set_dd(int m, int n, cmulti **B, int LDB, const double *Ar, int LDAr, const double *Ai, int LDAi)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_z(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_z(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see cset_z()
 @endif
 */
void cmat_set_all_z(int m, int n, cmulti **A, int LDA, dcomplex a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_z(MAT(A,i,j,LDA),a);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_dd(MAT(A,i,j,LDA),a_r,a_i)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_dd().
 @code{.c}
 cmat_set_all_dd(m, n, A, LDA, a_r, a_i);
 @endcode
 @see cset_dd()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_dd(MAT(A,i,j,LDA),a_r,a_i)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_dd() に従う。
 @code{.c}
 cmat_set_all_dd(m, n, A, LDA, a_r, a_i);
 @endcode
 @see cset_dd()
 @endif
 */
void cmat_set_all_dd(int m, int n, cmulti **A, int LDA, double a_r, double a_i)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_dd(MAT(A,i,j,LDA),a_r,a_i);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `cset_d(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `cset_d(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see cset_d()
 @endif
 */
void cmat_set_all_d(int m, int n, cmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_d(MAT(A,i,j,LDA),a);
    }
  }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_zeros(m, n, A, LDA);
 @endcode
 @see cmat_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_zeros(m, n, A, LDA);
 @endcode
 @see cmat_set_all_d()
 @endif
 */
void cmat_set_zeros(int m, int n, cmulti **A, int LDA)
{
  cmat_set_all_d(m,n,A,LDA,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_ones(m, n, A, LDA);
 @endcode
 @see cmat_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_ones(m, n, A, LDA);
 @endcode
 @see cmat_set_all_d()
 @endif
 */
void cmat_set_ones(int m, int n, cmulti **A, int LDA)
{
  cmat_set_all_d(m,n,A,LDA,1);
}

/**
 @if en
 @brief Set the identity pattern.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_eye(m, n, A, LDA);
 @endcode
 @see cset_d()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_eye(m, n, A, LDA);
 @endcode
 @see cset_d()
 @endif
 */
void cmat_set_eye(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cset_d(MAT(A,i,j,LDA),1); }
      else    { cset_d(MAT(A,i,j,LDA),0); }
    }
  }
}

/**
 @if en
 @brief Generate pseudorandom entries with scale a and offset b.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cd()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cd()
 @endif
 */
void cmat_set_rand(int m, int n, cmulti **A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_rand(MAT(A,i,j,LDA));
      cmul_cd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),a);
      cadd_cd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),b);
    }
  }
}


/**
 @if en
 @brief Set entries with column = row + offset.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] offset Column minus row. Zero selects the main diagonal.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_diag_c(m, n, A, LDA, a, offset);
 @endcode
 @see cset_c()
 @else
 @brief 列番号が行番号 + offset の位置に代入。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_diag_c(m, n, A, LDA, a, offset);
 @endcode
 @see cset_c()
 @endif
 */
void cmat_set_diag_c(int m, int n, cmulti **A, int LDA, cmulti *a, int offset)
{
  int i,j;
  for(i=0; i<m; i++){
    j=i+offset;
    if(i>=0 && j>=0 && i<m && j<n){
      cset_c(MAT(A,i,j,LDA),a);
    }
  }
}

/**
 @if en
 @brief Set entries with column = row + offset.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] offset Column minus row. Zero selects the main diagonal.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see cset_d()
 @else
 @brief 列番号が行番号 + offset の位置に代入。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see cset_d()
 @endif
 */
void cmat_set_diag_d(int m, int n, cmulti **A, int LDA, double a, int offset)
{
  int i,j;
  for(i=0; i<m; i++){
    j=i+offset;
    if(i>=0 && j>=0 && i<m && j<n){
      cset_d(MAT(A,i,j,LDA),a);
    }
  }
}



////////////////////////////////////////////////////////////////////////

/** @name cmulti型の行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=cget_z(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cget_z().
 @code{.c}
 cmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see cget_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=cget_z(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cget_z() に従う。
 @code{.c}
 cmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see cget_z()
 @endif
 */
void cmat_get_z(int m, int n, dcomplex *B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=cget_z(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=cget_d(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cget_d().
 @code{.c}
 cmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see cget_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=cget_d(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cget_d() に従う。
 @code{.c}
 cmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see cget_d()
 @endif
 */
void cmat_get_d(int m, int n, double *B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=cget_d(MAT(A,i,j,LDA));
    }
  }
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の行列の要素の配置に関する関数 */
/** @{ */

/**
 @if en
 @brief Exchange columns.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_swap(m, n, A, LDA, k, l);
 @endcode
 @see cvec_swap()
 @else
 @brief 列を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_swap(m, n, A, LDA, k, l);
 @endcode
 @see cvec_swap()
 @endif
 */
void cmat_cols_swap(int m, int n, cmulti **A, int LDA, int k, int l)
{
  if(k<n && l<n && k!=l){
    cvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
  }
}

/**
 @if en
 @brief Permute columns using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_swap_index(m, n, A, LDA, I);
 @endcode
 @see cmat_allocate_prec(), cvec_swap(), cmat_swap(), cmat_free()
 @else
 @brief I に従って列を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_swap_index(m, n, A, LDA, I);
 @endcode
 @see cmat_allocate_prec(), cvec_swap(), cmat_swap(), cmat_free()
 @endif
 */
void cmat_cols_swap_index(int m, int n, cmulti **A, int LDA, const int *I)
{
  int j,LDB;
  cmulti **B=NULL;
  LDB=m; B=cmat_allocate_prec(LDB,n,53);
  for(j=0; j<n; j++){ cvec_swap(m,&COL(B,j,LDB),&COL(A,I[j],LDA)); }
  cmat_swap(m,n,A,LDA,B,LDB);
  B=cmat_free(LDB,n,B);
}


/**
 @if en
 @brief Exchange rows.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see cswap()
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see cswap()
 @endif
 */
void cmat_swap_rows(int m, int n, cmulti **A, int LDA, int k, int l)
{
  int j;
  if(k<m && l<m){
    for(j=0; j<n; j++){
      cswap(MAT(A,k,j,LDA),MAT(A,l,j,LDA));
    }
  }
}

/**
 @if en
 @brief Rotate columns one position right.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_rotate_right(m, n, A, LDA);
 @endcode
 @see cvec_swap()
 @else
 @brief 列を右に一つ巡回移動。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_rotate_right(m, n, A, LDA);
 @endcode
 @see cvec_swap()
 @endif
 */
void cmat_cols_rotate_right(int m, int n, cmulti **A, int LDA)
{
  int j;
  for(j=n-1; j>0; j--){ cvec_swap(m,&COL(A,j,LDA),&COL(A,j-1,LDA)); }
}

/**
 @if en
 @brief Rotate columns one position left.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_rotate_left(m, n, A, LDA);
 @endcode
 @see cvec_swap()
 @else
 @brief 列を左に一つ巡回移動。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_rotate_left(m, n, A, LDA);
 @endcode
 @see cvec_swap()
 @endif
 */
void cmat_cols_rotate_left(int m, int n, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n-1; j++){ cvec_swap(m,&COL(A,j,LDA),&COL(A,j+1,LDA)); }
}


/** @} */

///////////////////////////////////

/** @name cmulti型の行列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cmat_copy_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_c()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cmat_copy_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_c()
 @endif
 */
void cmat_copy_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_r().
 @code{.c}
 cmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_r()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_r() に従う。
 @code{.c}
 cmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_r()
 @endif
 */
void cmat_copy_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_c(). A is m by n and B is n by m.
 @code{.c}
 cmat_transpose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_c()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 cmat_transpose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_c()
 @endif
 */
void cmat_transpose_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cset_r(). A is m by n and B is n by m.
 @code{.c}
 cmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_r()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cset_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 cmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cset_r()
 @endif
 */
void cmat_transpose_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Conjugate transpose. For `0 <= i < m, 0 <= j < n`, evaluate `cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cconj_c(). A is m by n and B is n by m.
 @code{.c}
 cmat_ctranspose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cconj_c()
 @else
 @brief 共役転置。`0 <= i < m, 0 <= j < n` の各添字で `cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cconj_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 cmat_ctranspose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cconj_c()
 @endif
 */
void cmat_ctranspose_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}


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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see cvec_copy_cvec()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see cvec_copy_cvec()
 @endif
 */
void cmat_copy_col_index(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    cvec_copy_cvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
  }
}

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
 @param[in] J Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_c()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @param[in] J 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_c()
 @endif
 */
void cmat_copy_index(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ cset_c(MAT(B,i,j,LDB),MAT(A,I[i],J[j],LDA)); }
    }
  }
}

/**
 @if en
 @brief Scatter into indexed destinations.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_c()
 @else
 @brief 添字で指定した出力位置にコピー。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @param[in] J 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_c()
 @endif
 */
void cmat_index_copy(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ cset_c(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Scatter into indexed destinations.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @param[in] J Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_index_copy_rmat(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_r()
 @else
 @brief 添字で指定した出力位置にコピー。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @param[in] J 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_index_copy_rmat(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see cset_r()
 @endif
 */
void cmat_index_copy_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ cset_r(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Real part. For `0 <= j < n, 0 <= i < m`, evaluate `rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rmat_real_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @else
 @brief 実部。`0 <= j < n, 0 <= i < m` の各添字で `rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rmat_real_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_real_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Real part. For `0 <= j < n, 0 <= i < m`, evaluate `rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rmat_real_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @else
 @brief 実部。`0 <= j < n, 0 <= i < m` の各添字で `rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rmat_real_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @endif
 */
void rmat_real_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= j < n, 0 <= i < m`, evaluate `rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rmat_imag_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @else
 @brief 虚部。`0 <= j < n, 0 <= i < m` の各添字で `rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rmat_imag_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_imag_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= j < n, 0 <= i < m`, evaluate `rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rmat_imag_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @else
 @brief 虚部。`0 <= j < n, 0 <= i < m` の各添字で `rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rmat_imag_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @endif
 */
void rmat_imag_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= j < n, 0 <= i < m`, evaluate `cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cconj_c().
 @code{.c}
 cmat_conj_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cconj_c()
 @else
 @brief 複素共役。`0 <= j < n, 0 <= i < m` の各添字で `cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cconj_c() に従う。
 @code{.c}
 cmat_conj_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cconj_c()
 @endif
 */
void cmat_conj_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= j < n, 0 <= i < m`, evaluate `cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cneg_c().
 @code{.c}
 cmat_neg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cneg_c()
 @else
 @brief 符号反転。`0 <= j < n, 0 <= i < m` の各添字で `cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cneg_c() に従う。
 @code{.c}
 cmat_neg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see cneg_c()
 @endif
 */
void cmat_neg_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rabs2_c().
 @code{.c}
 rmat_abs2_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs2_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rabs2_c() に従う。
 @code{.c}
 rmat_abs2_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs2_c()
 @endif
 */
void rmat_abs2_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cmat_add_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cmat_add_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cadd_cc()
 @endif
 */
void cmat_add_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cmat_add_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cmat_add_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cadd_cr()
 @endif
 */
void cmat_add_cmat_rmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cmat_add_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cmat_add_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cadd_cc()
 @endif
 */
void cmat_add_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat_sub_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat_sub_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat_sub_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 cmat_sub_rmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 cmat_sub_rmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_rc()
 @endif
 */
void cmat_sub_rmat_cmat(int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cmat_sub_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cmat_sub_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see csub_cr()
 @endif
 */
void cmat_sub_cmat_rmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}


/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat_sub_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat_sub_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat_sub_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti *a, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cmat_sub_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cmat_sub_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see csub_cc()
 @endif
 */
void cmat_sub_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}


/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cmat_mul_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cmat_mul_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmul_cc()
 @endif
 */
void cmat_mul_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cmat_mul_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cmat_mul_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cc()
 @endif
 */
void cmat_mul_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cmat_mul_cmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cmat_mul_cmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cr()
 @endif
 */
void cmat_mul_cmat_rscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cmul_cz().
 @code{.c}
 cmat_mul_cmat_zscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cz()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cmul_cz() に従う。
 @code{.c}
 cmat_mul_cmat_zscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cz()
 @endif
 */
void cmat_mul_cmat_zscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, dcomplex b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cmul_cd().
 @code{.c}
 cmat_mul_cmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cd()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cmul_cd() に従う。
 @code{.c}
 cmat_mul_cmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cmul_cd()
 @endif
 */
void cmat_mul_cmat_dscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 cmat_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cc(), cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 cmat_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cc(), cmat_copy_cmat()
 @endif
 */
void cmat_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=cmat_allocate_prec(l,n,cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        cadd_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z=A*B
      }
    }
  }
  cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=cmat_free(l,n,Z);
}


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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 cmat_mmul_rmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cr(), cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 cmat_mmul_rmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cr(), cmat_copy_cmat()
 @endif
 */
void cmat_mmul_rmat_cmat(int l, int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=cmat_allocate_prec(l,n,cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        cadd_mul_cr(MAT(Z,i,j,l),MAT(B,k,j,LDB),MAT(A,i,k,LDA)); // Z=A*B
      }
    }
  }
  cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=cmat_free(l,n,Z);
}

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 cmat_mmul_cmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cr(), cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 cmat_mmul_cmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_zero(), cadd_mul_cr(), cmat_copy_cmat()
 @endif
 */
void cmat_mmul_cmat_rmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=cmat_allocate_prec(l,n,cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        cadd_mul_cr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z=A*B
      }
    }
  }
  cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=cmat_free(l,n,Z);
}

/**
 @if en
 @brief Accumulate C = C + A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] C Initial data and updated result.
 @param[in] LDC Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 cmat_add_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_c(), cadd_mul_cc(), cmat_copy_cmat()
 @else
 @brief 積を加算 C = C + A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] C 初期値と更新後の値。
 @param[in] LDC 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 cmat_add_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_c(), cadd_mul_cc(), cmat_copy_cmat()
 @endif
 */
void cmat_add_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=cmat_allocate_prec(l,n,cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      cset_c(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	cadd_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z+=A*B
      }
    }
  }
  cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=cmat_free(l,n,Z);
}

/**
 @if en
 @brief Subtract C = C − A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] C Initial data and updated result.
 @param[in] LDC Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 cmat_sub_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_c(), csub_mul_cc(), cmat_copy_cmat()
 @else
 @brief 積を減算 C = C − A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] C 初期値と更新後の値。
 @param[in] LDC 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 cmat_sub_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cset_c(), csub_mul_cc(), cmat_copy_cmat()
 @endif
 */
void cmat_sub_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=cmat_allocate_prec(l,n,cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      cset_c(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	csub_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z-=A*B
      }
    }
  }
  cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=cmat_free(l,n,Z);
}

/**
 @if en
 @brief Rank-one update `B = A + a x y^H`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see callocate_prec(), cmat_get_prec_max(), cdot_cc(), cmul_cc(), cadd_cc()
 @else
 @brief 階数 1 の更新 `B = A + a x y^H`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see callocate_prec(), cmat_get_prec_max(), cdot_cc(), cmul_cc(), cadd_cc()
 @endif
 */
void cmat_rank1op(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a, cmulti **x, cmulti **y)
{
  int i,j;
  cmulti *value=NULL;
  value=callocate_prec(cmat_get_prec_max(m,n,B,LDB));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cdot_cc(value,y[j],x[i]);                     // vlaue=conj(y[j])*x[i]
      cmul_cc(value,a,value);                       // value=a*conj(y[j])*x[i]
      cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),value); // B(i,j)=A(i,j)+a*x[i]*conj(y[j])
    }
  }
  value=cmfree(value);
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_copy_cvec(m, n, A, LDA, a);
 @endcode
 @see cset_c(), cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_copy_cvec(m, n, A, LDA, a);
 @endcode
 @see cset_c(), cset_zero()
 @endif
 */
void cmat_diag_copy_cvec(int m, int n, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cset_c(MAT(A,i,j,LDA),a[i]); }
      else    { cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see cset_r(), cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see cset_r(), cset_zero()
 @endif
 */
void cmat_diag_copy_rvec(int m, int n, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cset_r(MAT(A,i,j,LDA),a[i]); }
      else    { cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_copy_c(m, n, A, LDA, a);
 @endcode
 @see cset_c(), cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_copy_c(m, n, A, LDA, a);
 @endcode
 @see cset_c(), cset_zero()
 @endif
 */
void cmat_diag_copy_c(int m, int n, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cset_c(MAT(A,i,j,LDA),a); }
      else    { cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see cset_r(), cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see cset_r(), cset_zero()
 @endif
 */
void cmat_diag_copy_r(int m, int n, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cset_r(MAT(A,i,j,LDA),a); }
      else    { cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}


/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_add_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cc(), cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_add_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cc(), cset_c()
 @endif
 */
void cmat_diag_add_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_add_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cc(), cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_add_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cc(), cset_c()
 @endif
 */
void cmat_diag_add_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cr(), cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cr(), cset_c()
 @endif
 */
void cmat_diag_add_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cadd_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cr(), cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see cadd_cr(), cset_c()
 @endif
 */
void cmat_diag_add_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ cadd_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_sub_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cc(), cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_sub_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cc(), cset_c()
 @endif
 */
void cmat_diag_sub_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ csub_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_sub_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cc(), cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_sub_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cc(), cset_c()
 @endif
 */
void cmat_diag_sub_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ csub_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cr(), cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cr(), cset_c()
 @endif
 */
void cmat_diag_sub_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ csub_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cr(), cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see csub_cr(), cset_c()
 @endif
 */
void cmat_diag_sub_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ csub_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat_div_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat_div_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat_div_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat_div_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat_div_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat_div_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti *a, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cmat_div_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cmat_div_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cmat_div_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Invert a square matrix by solving A B = I.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning The solver status is not returned. Check nonsingularity before inversion.
 @code{.c}
 cmat_inv_cmat(n, B, LDB, A, LDA);
 @endcode
 @see cmat_set_eye(), csolve()
 @else
 @brief A B = I を解いて逆行列を計算。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 求解の状態値を返さないため逆行列の計算前に正則性を確認する。
 @code{.c}
 cmat_inv_cmat(n, B, LDB, A, LDA);
 @endcode
 @see cmat_set_eye(), csolve()
 @endif
 */
void cmat_inv_cmat(int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int info;
  cmat_set_eye(n,n,B,LDB);
  csolve(n,n,B,LDB,A,LDA,&info);
}

/**
 @if en
 @brief Integer matrix power B = A^p.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] p Integer exponent. For p < 0 supply an invertible matrix.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning The solver status is not returned. Check nonsingularity before inversion.
 @code{.c}
 cmat_power(n, B, LDB, A, LDA, p);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_inv_cmat(), cmat_set_eye(), cmat_copy_cmat()
 @else
 @brief 行列の整数乗 B = A^p。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] p 整数指数。負なら正則行列を渡す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 求解の状態値を返さないため逆行列の計算前に正則性を確認する。
 @code{.c}
 cmat_power(n, B, LDB, A, LDA, p);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_inv_cmat(), cmat_set_eye(), cmat_copy_cmat()
 @endif
 */
void cmat_power(int n, cmulti **B, int LDB, cmulti **A, int LDA, int p)
{
  int LDZ,i;
  cmulti **Z=NULL;
  LDZ=n; Z=cmat_allocate_prec(LDZ,n,cmat_get_prec_max(n,n,B,LDB));
  if(p<0){
    cmat_inv_cmat(n,Z,LDZ,A,LDA);
    cmat_power(n,B,LDB,Z,LDZ,-p);
  }else if(p==0){
    cmat_set_eye(n,n,B,LDB);
  }else if(p==1){
    cmat_copy_cmat(n,n,B,LDB,A,LDA);
  }else{
    cmat_copy_cmat(n,n,B,LDB,A,LDA);
    for(i=1; i<p; i++){
      cmat_mmul_cmat_cmat(n,n,n,Z,LDZ,B,LDB,A,LDA);
      cmat_copy_cmat(n,n,B,LDB,Z,LDZ);
    }
  }
  Z=cmat_free(LDZ,n,Z);
}

/**
 @if en
 @brief Absolute value. For `0 <= j < n, 0 <= i < m`, evaluate `rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rabs_c().
 @code{.c}
 cmat_abs(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs_c()
 @else
 @brief 絶対値。`0 <= j < n, 0 <= i < m` の各添字で `rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rabs_c() に従う。
 @code{.c}
 cmat_abs(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs_c()
 @endif
 */
void cmat_abs(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rarg_c().
 @code{.c}
 cmat_arg(m, n, B, LDB, A, LDA);
 @endcode
 @see rarg_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rarg_c() に従う。
 @code{.c}
 cmat_arg(m, n, B, LDB, A, LDA);
 @endcode
 @see rarg_c()
 @endif
 */
void cmat_arg(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

//追加

/**
 @if en
 @brief Sum the entries per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sum_cmat(m, n, B, A, LDA);
 @endcode
 @see csum_cvec()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sum_cmat(m, n, B, A, LDA);
 @endcode
 @see csum_cvec()
 @endif
 */
void cvec_sum_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ csum_cvec(B[j],m,&COL(A,j,LDA)); }
}

//ここまで

/**
 @if en
 @brief Maximum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_max_cmat(m, n, B, A, LDA);
 @endcode
 @see cmax_cvec()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_max_cmat(m, n, B, A, LDA);
 @endcode
 @see cmax_cvec()
 @endif
 */
void cvec_max_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ cmax_cvec(B[j],m,&COL(A,j,LDA)); }
}

/**
 @if en
 @brief Minimum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_min_cmat(m, n, B, A, LDA);
 @endcode
 @see cmin_cvec()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_min_cmat(m, n, B, A, LDA);
 @endcode
 @see cmin_cvec()
 @endif
 */
void cvec_min_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ cmin_cvec(B[j],m,&COL(A,j,LDA)); }
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @endif
 */
void cmat_max_abs(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,MAT(A,0,0,LDA));  // value=abs(x[0])^2
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs2_c(a,MAT(A,i,j,LDA));  // a=abs(x[i])^2
      if(gt_rr(a,value)){            // a>value
	rset_r(value,a);         // value=a
      }
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);            // free
}

/**
 @if en
 @brief Maximum absolute component.
 @param[out] value Result storage for value.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_max_absc(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @else
 @brief 成分別絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_max_absc(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @endif
 */
void cmat_max_absc(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs_r(value,C_R(MAT(A,0,0,LDA)));
  rabs_r(a,C_I(MAT(A,0,0,LDA)));
  if(gt_rr(a,value)){ rset_r(value,a); }
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs_r(a,C_R(MAT(A,i,j,LDA)));
      if(gt_rr(a,value)){ rset_r(value,a); }
      rabs_r(a,C_I(MAT(A,i,j,LDA)));
      if(gt_rr(a,value)){ rset_r(value,a); }
    }
  }
  a=rmfree(a);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @endif
 */
void cmat_min_abs(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,MAT(A,0,0,LDA));  // value=abs(x[0])^2
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs2_c(a,MAT(A,i,j,LDA));    // a=abs(x[i])^2
      if(lt_rr(a,value)){ // a<value
	rset_r(value,a); // value=a
      }
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);         // free
}

/**
 @if en
 @brief Normalize each column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see cvec_normalize_cvec()
 @else
 @brief 各列を正規化。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see cvec_normalize_cvec()
 @endif
 */
void cmat_cols_normalize(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    cvec_normalize_cvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
  }
}

/**
 @if en
 @brief Normalize column directions and signs.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see cvec_normalize_sgn_cvec()
 @else
 @brief 列の方向と符号を正規化。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see cvec_normalize_sgn_cvec()
 @endif
 */
void cmat_cols_normalize_sgn(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    cvec_normalize_sgn_cvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
  }
}

/**
 @if en
 @brief Column maxima of absolute differences.
 @param[out] x Result storage for x.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see rmax_abs_sub_cvec_cvec()
 @else
 @brief 差の絶対値の列別最大値。
 @param[out] x 結果 x の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see rmax_abs_sub_cvec_cvec()
 @endif
 */
void cmat_cols_max_abs_sub(rmulti **x, int m, int n, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    rmax_abs_sub_cvec_cvec(x[j],m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/**
 @if en
 @brief Column maxima of absolute differences.
 @param[out] y Result storage for y.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_cols_max_abs_sub_cvec(y, m, n, A, LDA, x);
 @endcode
 @see rmax_abs_sub_cvec_cvec()
 @else
 @brief 差の絶対値の列別最大値。
 @param[out] y 結果 y の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_cols_max_abs_sub_cvec(y, m, n, A, LDA, x);
 @endcode
 @see rmax_abs_sub_cvec_cvec()
 @endif
 */
void cmat_cols_max_abs_sub_cvec(rmulti **y, int m, int n, cmulti **A, int LDA, cmulti **x)
{
  int j;
  for(j=0; j<n; j++){
    rmax_abs_sub_cvec_cvec(y[j],m,&COL(A,j,LDA),x);
  }
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の行列の要素の比較に関する関数 */
/** @{ */

/**
 @if en
 @brief Compare entries in storage order.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Compare entries in storage order (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`, `-1`, `+1`, `0`.
 @code{.c}
 int result = cmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see cmp_cc()
 @else
 @brief 格納順に要素を比較。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 格納順に要素を比較（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`, `-1`, `+1`, `0`。
 @code{.c}
 int result = cmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see cmp_cc()
 @endif
 */
int cmat_cmp(int m, int n, cmulti **A, int LDA, int k, int l, cmulti **B, int LDB)
{
  int i,j,value;
  for(j=0; j<MIN2(n,l); j++){
    for(i=0; i<MIN2(m,k); i++){
      value=cmp_cc(MAT(A,i,j,LDA),MAT(B,i,j,LDB));
      if(value!=0){ return value; } // X!=Y
    }
  }
  if     (m<k){ return -1; } // X<Y
  else if(m>k){ return +1; } // X>Y
  if     (n<l){ return -1; } // X<Y
  else if(n>l){ return +1; } // X>Y
  return 0; // X=Y
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name cmulti型の写像に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate a list of expressions in matrix form.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] f Input f.
 @param[in] l Dimension l.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), cvec_func(), cset_nan()
 @else
 @brief 式リストを行列形式で評価。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] f 入力 f。
 @param[in] l 寸法 l。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), cvec_func(), cset_nan()
 @endif
 */
void cmat_func_list2(int m, int n, cmulti **A, int LDA, func_t *f, int l, cmulti **x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(func_is_list(f) && i<func_asize(f) && func_is_list(func_aget(f,i)) && j<func_asize(func_aget(f,i))){
	cvec_func(MAT(A,i,j,LDA),func_aget(func_aget(f,i),j),l,x);
      }else{ cset_nan(MAT(A,i,j,LDA)); }
    }
  }
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name 未処理 */
/** @{ */

/**
 @if en
 @brief Compute n(n−1)/2 column-pair angles in degrees.
 @param[out] angle Result storage for angle.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmat_angle_deg_list(angle, m, n, A, LDA);
 @endcode
 @see rdeg_angle_cvec_cvec()
 @else
 @brief 全 n(n−1)/2 組の列間角度を度単位で計算。
 @param[out] angle 結果 angle の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmat_angle_deg_list(angle, m, n, A, LDA);
 @endcode
 @see rdeg_angle_cvec_cvec()
 @endif
 */
void cmat_angle_deg_list(rmulti **angle, int m, int n, cmulti **A, int LDA)
{
  int i,j,k=0;
  for(i=0; i<n; i++){
    for(j=i+1; j<n; j++){
      rdeg_angle_cvec_cvec(angle[k++],m,&COL(A,i,LDA),&COL(A,j,LDA));
    }
  }
}

/** @} */

//EOF
