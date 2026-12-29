/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<string.h>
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
 @param[in] n Number of columns.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat_free() using the same dimensions.
 @details Initialize all components to NaN at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cmat_allocate(LDA, n);
 @endcode
 @see cmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 列数。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat_free() を呼んで解放する。
 @details 全成分を MPFR の既定精度の NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cmat_allocate(LDA, n);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **libis_cmat_allocate(int LDA, int n)
{
  return libis_cvec_allocate(libis_count(LDA,n));
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat_free() using the same dimensions.
 @details Initialize all components to NaN. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 cmulti ** result = libis_cmat_allocate_prec(LDA, n, prec);
 @endcode
 @see cmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat_free() を呼んで解放する。
 @details 全成分を NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 cmulti ** result = libis_cmat_allocate_prec(LDA, n, prec);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **libis_cmat_allocate_prec(int LDA, int n, int prec)
{
  return libis_cvec_allocate_prec(libis_count(LDA,n),prec);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] B Input B.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cmat_allocate_clone(LDB, n, B);
 @endcode
 @see cmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] B 入力 B。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cmat_allocate_clone(LDB, n, B);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **libis_cmat_allocate_clone(int LDB, int n, cmulti **B)
{
  return libis_cvec_allocate_clone_cvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] B Input B.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Imaginary parts are zero at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cmat_allocate_clone_rmat(LDB, n, B);
 @endcode
 @see cmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] B 入力 B。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 虚部には MPFR の既定精度で 0 を設定する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cmat_allocate_clone_rmat(LDB, n, B);
 @endcode
 @see cmat.c
 @endif
 */
cmulti **libis_cmat_allocate_clone_rmat(int LDB, int n, rmulti **B)
{
  return libis_cvec_allocate_clone_rvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Release the allocation.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] A Original allocation or NULL. Pass the original dimensions.
 @return NULL. All aliases become invalid.
 @details Release each element and then the pointer array.
 @code{.c}
 cmulti ** result = libis_cmat_free(LDA, n, A);
 @endcode
 @see libis_cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] A 確保した領域または NULL。寸法は確保時と同じ値を渡す。
 @return NULL。別名参照も無効になる。
 @details 全要素を解放してからポインタ配列を解放する。
 @code{.c}
 cmulti ** result = libis_cmat_free(LDA, n, A);
 @endcode
 @see libis_cmfree()
 @endif
 */
cmulti **libis_cmat_free(int LDA, int n, cmulti **A)
{
  int i,j;
  if(A==NULL) return NULL;
  for(j=0; j<n; j++){
    for(i=0; i<LDA; i++){
      MAT(A,i,j,LDA)=libis_cmfree(MAT(A,i,j,LDA));
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cround(MAT(A,i,j,LDA),prec)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cround().
 @code{.c}
 libis_cmat_round(m, n, A, LDA, prec);
 @endcode
 @see libis_cround()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cround(MAT(A,i,j,LDA),prec)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cround() に従う。
 @code{.c}
 libis_cmat_round(m, n, A, LDA, prec);
 @endcode
 @see libis_cround()
 @endif
 */
void libis_cmat_round(int m, int n, cmulti **A, int LDA, int prec)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cround(MAT(A,i,j,LDA),prec);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cmat_clone(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cclone_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Copy real values and their precision. Set imaginary parts to zero without changing their precision. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cclone_r().
 @code{.c}
 libis_cmat_clone_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_r()
 @else
 @brief 実部には値と精度を複製し、虚部は精度を変えずに 0 にする。`0 <= j < n, 0 <= i < m` の各添字で `libis_cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cclone_r() に従う。
 @code{.c}
 libis_cmat_clone_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_r()
 @endif
 */
void libis_cmat_clone_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `libis_cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cclone_c(). A is m by n and B is n by m.
 @code{.c}
 libis_cmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `libis_cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_cmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cmat_clone_t(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_cclone_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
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
 libis_cmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see libis_cvec_swap()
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
 libis_cmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see libis_cvec_swap()
 @endif
 */
void libis_cmat_swap(int m, int n, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    libis_cvec_swap(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の行列の型変換に関する関数 */
/** @{ */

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
 @param[in] digits Precision for formatting. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_cmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see libis_char_renew()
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_cmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_cmat_get_s(int m, int n, char **B, int LDB, cmulti **A, int LDA, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  if(!format || !strchr("aAeEfFgG",format)) format='g';
  if(digits<0) digits=6;
  LIBIS_FORMAT(f,"%%-.%dR%c%%+.%dR%ci",digits,format,digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,C_R(MAT(A,i,j,LDA)),C_I(MAT(A,i,j,LDA)));
      MAT(B,i,j,LDB)=libis_char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}


/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の行列のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=libis_cget_prec(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cget_prec().
 @code{.c}
 libis_cmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_cget_prec()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=libis_cget_prec(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cget_prec() に従う。
 @code{.c}
 libis_cmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_cget_prec()
 @endif
 */
void libis_cmat_get_prec(int m, int n, int *P, int LDP, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=libis_cget_prec(MAT(A,i,j,LDA));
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
 @return Maximum element precision in bits, or zero for empty input.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see libis_cget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 最大の要素精度（ビット）。空の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see libis_cget_prec()
 @endif
 */
int libis_cmat_get_prec_max(int m, int n, cmulti **A, int LDA)
{
  int value,p,i=0,j=0;
  value=0;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=libis_cget_prec(MAT(A,i,j,LDA));
      if(p>=value){ value=p; }
    }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=libis_cget_exp(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cget_exp().
 @code{.c}
 libis_cmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_cget_exp()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=libis_cget_exp(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cget_exp() に従う。
 @code{.c}
 libis_cmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_cget_exp()
 @endif
 */
void libis_cmat_get_exp(int m, int n, int *P, int LDP, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=libis_cget_exp(MAT(A,i,j,LDA));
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
 @return Maximum element exponent, or zero when m or n is zero.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see libis_cget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 各要素の指数の最大値。m または n が 0 の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see libis_cget_exp()
 @endif
 */
int libis_cmat_get_exp_max(int m, int n, cmulti **A, int LDA)
{
  if(m<=0 || n<=0) return 0;
  int value,p,i=0,j=0;
  value=libis_cget_exp(MAT(A,i,j,LDA));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=libis_cget_exp(MAT(A,i,j,LDA));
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_is_number(m, n, A, LDA);
 @endcode
 @see libis_cis_number()
 @else
 @brief 全要素の数値判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_is_number(m, n, A, LDA);
 @endcode
 @see libis_cis_number()
 @endif
 */
int libis_cmat_is_number(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!libis_cis_number(MAT(A,i,j,LDA))){ return 0; }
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_has_nan(m, n, A, LDA);
 @endcode
 @see libis_cis_nan()
 @else
 @brief NaN を検出。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_has_nan(m, n, A, LDA);
 @endcode
 @see libis_cis_nan()
 @endif
 */
int libis_cmat_has_nan(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(libis_cis_nan(MAT(A,i,j,LDA))){ return 1; }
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_is_real(m, n, A, LDA);
 @endcode
 @see libis_cis_real()
 @else
 @brief 実数値の判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 実数値の判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_is_real(m, n, A, LDA);
 @endcode
 @see libis_cis_real()
 @endif
 */
int libis_cmat_is_real(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!libis_cis_real(MAT(A,i,j,LDA))){ return 0; }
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
 @param[in] format One of a, e, f, g or their uppercase forms. Other characters select g.
 @param[in] digits Precision for formatting. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_cmat_get_s(), libis_smat_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format a、e、f、g またはその大文字。その他の文字は g とする。
 @param[in] digits 表示精度。負の値なら 6 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_cmat_get_s(), libis_smat_print(), libis_svec_free()
 @endif
 */
void libis_cmat_print(int m, int n, cmulti **A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(libis_count(m,n));
  libis_cmat_get_s(m,n,s,m,A,LDA,format,digits);
  libis_smat_print(m,n,s,m,name);
  s=libis_svec_free(libis_count(m,n),s);
}

/**
 @if en
 @brief Write zero-based row and column indices followed by the real and imaginary parts, one element per line in column-major order.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_cmat_save(m, n, A, LDA, digits, "%s", "matrix.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 列優先順に 1 行 1 要素で、0 始まりの行番号、列番号、実部、虚部を書き出す。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_cmat_save(m, n, A, LDA, digits, "%s", "matrix.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_cmat_save(int m, int n, cmulti **A, int LDA, int digits, char* fmt, ...)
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
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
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
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Read m*n values in column-major order. Read one line per element using libis_cset_s(). Do not include index columns.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_cmat_load(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see libis_cset_s()
 @else
 @brief 列優先で m*n 個の値を読み込む。1 要素につき 1 行を libis_cset_s() に渡す。添字列は含めないこと。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_cmat_load(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see libis_cset_s()
 @endif
 */
void libis_cmat_load(int m, int n, cmulti **A, int LDA, char* fmt, ...)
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
  if((fid=fopen(fname,"r"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // real
  for(j=0;j<n;j++){
    for(i=0;i<m;i++){
      if(fgets(str,100000,fid)==NULL){ ERROR_AT; LIBIS_FAIL(); }
      libis_cset_s(MAT(A,i,j,LDA),str);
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
 libis_cmat_bin_save(m, n, A, LDA, "%s", "data.bin");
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
 libis_cmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_cmat_bin_save(int m, int n, cmulti **A, int LDA, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with libis_cmat_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL. Pass distinct dimension pointers. The result has leading dimension m.
 @code{.c}
 cmulti ** result = libis_cmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_cmat_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。 寸法の格納先は別々に渡す。結果の列間隔は m。
 @code{.c}
 cmulti ** result = libis_cmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
cmulti **libis_cmat_bin_load(int *m, int *n, char* fmt, ...)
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
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_nan(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_nan().
 @code{.c}
 libis_cmat_set_nan(m, n, A, LDA);
 @endcode
 @see libis_cset_nan()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_nan(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_nan() に従う。
 @code{.c}
 libis_cmat_set_nan(m, n, A, LDA);
 @endcode
 @see libis_cset_nan()
 @endif
 */
void libis_cmat_set_nan(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_nan(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cmat_set_z(int m, int n, cmulti **B, int LDB, const dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_z(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat_set_d(int m, int n, cmulti **B, int LDB, const double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] Ar Input array indexed in the expression.
 @param[in] LDAr Physical extent used in the offset below, in elements.
 @param[in] Ai Input array indexed in the expression.
 @param[in] LDAi Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_dd().
 @code{.c}
 libis_cmat_set_dd(m, n, B, LDB, Ar, LDAr, Ai, LDAi);
 @endcode
 @see libis_cset_dd()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Ar 式中の添字で参照する入力配列。
 @param[in] LDAr 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Ai 式中の添字で参照する入力配列。
 @param[in] LDAi 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_dd() に従う。
 @code{.c}
 libis_cmat_set_dd(m, n, B, LDB, Ar, LDAr, Ai, LDAi);
 @endcode
 @see libis_cset_dd()
 @endif
 */
void libis_cmat_set_dd(int m, int n, cmulti **B, int LDB, const double *Ar, int LDAr, const double *Ai, int LDAi)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_dd(MAT(B,i,j,LDB),MAT(Ar,i,j,LDAr),MAT(Ai,i,j,LDAi));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_z(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_z(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cmat_set_all_z(m, n, A, LDA, a);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cmat_set_all_z(int m, int n, cmulti **A, int LDA, dcomplex a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_z(MAT(A,i,j,LDA),a);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_dd(MAT(A,i,j,LDA),a_r,a_i)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_dd().
 @code{.c}
 libis_cmat_set_all_dd(m, n, A, LDA, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_dd(MAT(A,i,j,LDA),a_r,a_i)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_dd() に従う。
 @code{.c}
 libis_cmat_set_all_dd(m, n, A, LDA, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @endif
 */
void libis_cmat_set_all_dd(int m, int n, cmulti **A, int LDA, double a_r, double a_i)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_dd(MAT(A,i,j,LDA),a_r,a_i);
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_d(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_cset_d(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat_set_all_d(int m, int n, cmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_d(MAT(A,i,j,LDA),a);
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
 libis_cmat_set_zeros(m, n, A, LDA);
 @endcode
 @see libis_cmat_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_set_zeros(m, n, A, LDA);
 @endcode
 @see libis_cmat_set_all_d()
 @endif
 */
void libis_cmat_set_zeros(int m, int n, cmulti **A, int LDA)
{
  libis_cmat_set_all_d(m,n,A,LDA,0);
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
 libis_cmat_set_ones(m, n, A, LDA);
 @endcode
 @see libis_cmat_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_set_ones(m, n, A, LDA);
 @endcode
 @see libis_cmat_set_all_d()
 @endif
 */
void libis_cmat_set_ones(int m, int n, cmulti **A, int LDA)
{
  libis_cmat_set_all_d(m,n,A,LDA,1);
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
 libis_cmat_set_eye(m, n, A, LDA);
 @endcode
 @see libis_cset_d()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_set_eye(m, n, A, LDA);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat_set_eye(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cset_d(MAT(A,i,j,LDA),1); }
      else    { libis_cset_d(MAT(A,i,j,LDA),0); }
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
 libis_cmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cd()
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
 libis_cmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cd()
 @endif
 */
void libis_cmat_set_rand(int m, int n, cmulti **A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_rand(MAT(A,i,j,LDA));
      libis_cmul_cd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),a);
      libis_cadd_cd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),b);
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
 @param[in] offset Column minus row. Zero selects the main diagonal. Out-of-range diagonals leave A unchanged.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_set_diag_c(m, n, A, LDA, a, offset);
 @endcode
 @see libis_cset_c()
 @else
 @brief 列番号が行番号 + offset の位置に代入。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。範囲外では A を変更しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_set_diag_c(m, n, A, LDA, a, offset);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat_set_diag_c(int m, int n, cmulti **A, int LDA, cmulti *a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    libis_cset_c(MAT(A,i,j,LDA),a);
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
 @param[in] offset Column minus row. Zero selects the main diagonal. Out-of-range diagonals leave A unchanged.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see libis_cset_d()
 @else
 @brief 列番号が行番号 + offset の位置に代入。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。範囲外では A を変更しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat_set_diag_d(int m, int n, cmulti **A, int LDA, double a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    libis_cset_d(MAT(A,i,j,LDA),a);
  }
}



////////////////////////////////////////////////////////////////////////

/** @name cmulti型の行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=libis_cget_z(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cget_z().
 @code{.c}
 libis_cmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cget_z()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=libis_cget_z(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cget_z() に従う。
 @code{.c}
 libis_cmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cget_z()
 @endif
 */
void libis_cmat_get_z(int m, int n, dcomplex *B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=libis_cget_z(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=libis_cget_d(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cget_d().
 @code{.c}
 libis_cmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cget_d()
 @else
 @brief 実部だけを取り出す。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=libis_cget_d(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cget_d() に従う。
 @code{.c}
 libis_cmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cget_d()
 @endif
 */
void libis_cmat_get_d(int m, int n, double *B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=libis_cget_d(MAT(A,i,j,LDA));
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
 @param[in] k First zero-based column index.
 @param[in] l Second zero-based column index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_cvec_swap()
 @else
 @brief 列を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の列番号（0 始まり）。
 @param[in] l 二つ目の列番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_cvec_swap()
 @endif
 */
void libis_cmat_swap_columns(int m, int n, cmulti **A, int LDA, int k, int l)
{
  if(k>=0 && l>=0 && k<n && l<n && k!=l){
    libis_cvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
  }
}

/**
 @if en
 @brief Permute columns using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Permutation of 0 through n−1. Output column j takes input column I[j].
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cvec_swap(), libis_cmat_swap(), libis_cmat_free()
 @else
 @brief I に従って列を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 から n−1 までの置換。出力の列 j に入力の列 I[j] を移す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cvec_swap(), libis_cmat_swap(), libis_cmat_free()
 @endif
 */
void libis_cmat_swap_index(int m, int n, cmulti **A, int LDA, const int *I)
{
  int j,LDB;
  cmulti **B=NULL;
  LDB=m; B=libis_cmat_allocate_prec(LDB,n,53);
  for(j=0; j<n; j++){ libis_cvec_swap(m,&COL(B,j,LDB),&COL(A,I[j],LDA)); }
  libis_cmat_swap(m,n,A,LDA,B,LDB);
  B=libis_cmat_free(LDB,n,B);
}


/**
 @if en
 @brief Exchange rows.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k First zero-based row index.
 @param[in] l Second zero-based row index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see libis_cswap()
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 一つ目の行番号（0 始まり）。
 @param[in] l 二つ目の行番号（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see libis_cswap()
 @endif
 */
void libis_cmat_swap_rows(int m, int n, cmulti **A, int LDA, int k, int l)
{
  int j;
  if(k>=0 && l>=0 && k<m && l<m){
    for(j=0; j<n; j++){
      libis_cswap(MAT(A,k,j,LDA),MAT(A,l,j,LDA));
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
 libis_cmat_cols_rotate_right(m, n, A, LDA);
 @endcode
 @see libis_cvec_swap()
 @else
 @brief 列を右に一つ巡回移動。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_cols_rotate_right(m, n, A, LDA);
 @endcode
 @see libis_cvec_swap()
 @endif
 */
void libis_cmat_cols_rotate_right(int m, int n, cmulti **A, int LDA)
{
  int j;
  for(j=n-1; j>0; j--){ libis_cvec_swap(m,&COL(A,j,LDA),&COL(A,j-1,LDA)); }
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
 libis_cmat_cols_rotate_left(m, n, A, LDA);
 @endcode
 @see libis_cvec_swap()
 @else
 @brief 列を左に一つ巡回移動。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_cols_rotate_left(m, n, A, LDA);
 @endcode
 @see libis_cvec_swap()
 @endif
 */
void libis_cmat_cols_rotate_left(int m, int n, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n-1; j++){ libis_cvec_swap(m,&COL(A,j,LDA),&COL(A,j+1,LDA)); }
}


/** @} */

///////////////////////////////////

/** @name cmulti型の行列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cmat_copy_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_c()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cmat_copy_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat_copy_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_r().
 @code{.c}
 libis_cmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_r()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `libis_cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。
 @code{.c}
 libis_cmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cmat_copy_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `libis_cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_c(). A is m by n and B is n by m.
 @code{.c}
 libis_cmat_transpose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_c()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `libis_cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_cmat_transpose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat_transpose_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_cset_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `libis_cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cset_r(). A is m by n and B is n by m.
 @code{.c}
 libis_cmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_r()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `libis_cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_cmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cmat_transpose_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_cset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Conjugate transpose. For `0 <= i < m, 0 <= j < n`, evaluate `libis_cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cconj_c(). A is m by n and B is n by m.
 @code{.c}
 libis_cmat_ctranspose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cconj_c()
 @else
 @brief 共役転置。`0 <= i < m, 0 <= j < n` の各添字で `libis_cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cconj_c() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_cmat_ctranspose_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cconj_c()
 @endif
 */
void libis_cmat_ctranspose_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_cconj_c(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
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
 libis_cmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_cvec_copy_cvec()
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
 libis_cmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_cvec_copy_cvec()
 @endif
 */
void libis_cmat_copy_col_index(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    libis_cvec_copy_cvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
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
 @param[in] I Zero-based row indices. If I or J is NULL, no entries are written.
 @param[in] J Zero-based column indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_c()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 始まりの行添字。I または J が NULL の場合は書き込まない。
 @param[in] J 0 始まりの列添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat_copy_index(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ libis_cset_c(MAT(B,i,j,LDB),MAT(A,I[i],J[j],LDA)); }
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
 @param[in] I Zero-based row indices. If I or J is NULL, no entries are written.
 @param[in] J Zero-based column indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_c()
 @else
 @brief 添字で指定した出力位置にコピー。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 始まりの行添字。I または J が NULL の場合は書き込まない。
 @param[in] J 0 始まりの列添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat_index_copy(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ libis_cset_c(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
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
 @param[in] I Zero-based row indices. If I or J is NULL, no entries are written.
 @param[in] J Zero-based column indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_index_copy_rmat(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_r()
 @else
 @brief 添字で指定した出力位置にコピー。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 始まりの行添字。I または J が NULL の場合は書き込まない。
 @param[in] J 0 始まりの列添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_index_copy_rmat(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cmat_index_copy_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ libis_cset_r(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Real part. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat_real_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @else
 @brief 実部。`0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat_real_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_real_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Real part. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rmat_real_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 実部。`0 <= j < n, 0 <= i < m` の各添字で `libis_rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rmat_real_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat_real_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rclone_r(MAT(B,i,j,LDB),C_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat_imag_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @else
 @brief 虚部。`0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat_imag_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_imag_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rmat_imag_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 虚部。`0 <= j < n, 0 <= i < m` の各添字で `libis_rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rmat_imag_cmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat_imag_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rclone_r(MAT(B,i,j,LDB),C_I(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cconj_c().
 @code{.c}
 libis_cmat_conj_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cconj_c()
 @else
 @brief 複素共役。`0 <= j < n, 0 <= i < m` の各添字で `libis_cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cconj_c() に従う。
 @code{.c}
 libis_cmat_conj_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cconj_c()
 @endif
 */
void libis_cmat_conj_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cconj_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cneg_c().
 @code{.c}
 libis_cmat_neg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cneg_c()
 @else
 @brief 符号反転。`0 <= j < n, 0 <= i < m` の各添字で `libis_cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cneg_c() に従う。
 @code{.c}
 libis_cmat_neg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cneg_c()
 @endif
 */
void libis_cmat_neg_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cneg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rabs2_c().
 @code{.c}
 libis_rmat_abs2_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs2_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rabs2_c() に従う。
 @code{.c}
 libis_rmat_abs2_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs2_c()
 @endif
 */
void libis_rmat_abs2_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs2_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cmat_add_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cmat_add_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cmat_add_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cmat_add_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cmat_add_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cmat_add_cmat_rmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cadd_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cmat_add_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cmat_add_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cmat_add_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cadd_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat_sub_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat_sub_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat_sub_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cmat_sub_rmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cmat_sub_rmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cmat_sub_rmat_cmat(int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_csub_rc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cmat_sub_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cmat_sub_cmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cmat_sub_cmat_rmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_csub_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}


/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat_sub_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat_sub_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat_sub_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti *a, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_csub_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat_sub_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat_sub_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat_sub_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_csub_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}


/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cmat_mul_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cmat_mul_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cmat_mul_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cmat_mul_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cmat_mul_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cmat_mul_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cmul_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cmat_mul_cmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cmat_mul_cmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cmat_mul_cmat_rscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cmul_cr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cmul_cz().
 @code{.c}
 libis_cmat_mul_cmat_zscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cz()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cmul_cz() に従う。
 @code{.c}
 libis_cmat_mul_cmat_zscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cz()
 @endif
 */
void libis_cmat_mul_cmat_zscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, dcomplex b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cmul_cz(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cmul_cd().
 @code{.c}
 libis_cmat_mul_cmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cd()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cmul_cd() に従う。
 @code{.c}
 libis_cmat_mul_cmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cmul_cd()
 @endif
 */
void libis_cmat_mul_cmat_dscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cmul_cd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 @details Use valid dimensions and indices. A temporary matrix holds the result before C is written, so C may coincide with an input. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_cmat_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、結果は一時行列に計算してから C に書き込むため、C と入力は同じ領域でもよい。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_cmat_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=libis_cmat_allocate_prec(l,n,libis_cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        libis_cadd_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // accumulate A(i,k)*B(k,j) into Z(i,j)
      }
    }
  }
  libis_cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_cmat_free(l,n,Z);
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
 @details Use valid dimensions and indices. A temporary matrix holds the result before C is written, so C may coincide with an input. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_cmat_mmul_rmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cr(), libis_cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、結果は一時行列に計算してから C に書き込むため、C と入力は同じ領域でもよい。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_cmat_mmul_rmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cr(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_mmul_rmat_cmat(int l, int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=libis_cmat_allocate_prec(l,n,libis_cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        libis_cadd_mul_cr(MAT(Z,i,j,l),MAT(B,k,j,LDB),MAT(A,i,k,LDA)); // accumulate A(i,k)*B(k,j) into Z(i,j)
      }
    }
  }
  libis_cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_cmat_free(l,n,Z);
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
 @details Use valid dimensions and indices. A temporary matrix holds the result before C is written, so C may coincide with an input. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_cmat_mmul_cmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cr(), libis_cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、結果は一時行列に計算してから C に書き込むため、C と入力は同じ領域でもよい。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_cmat_mmul_cmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cr(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_mmul_cmat_rmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=libis_cmat_allocate_prec(l,n,libis_cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_cset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        libis_cadd_mul_cr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // accumulate A(i,k)*B(k,j) into Z(i,j)
      }
    }
  }
  libis_cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_cmat_free(l,n,Z);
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
 @details Use valid dimensions and indices. A temporary matrix holds the result before C is written, so C may coincide with an input. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_cmat_add_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、結果は一時行列に計算してから C に書き込むため、C と入力は同じ領域でもよい。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_cmat_add_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_add_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=libis_cmat_allocate_prec(l,n,libis_cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_cset_c(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	libis_cadd_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z+=A*B
      }
    }
  }
  libis_cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_cmat_free(l,n,Z);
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
 @details Use valid dimensions and indices. A temporary matrix holds the result before C is written, so C may coincide with an input. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_cmat_sub_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cmat_copy_cmat()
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
 @details 有効な寸法と添字を使い、結果は一時行列に計算してから C に書き込むため、C と入力は同じ領域でもよい。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_cmat_sub_mmul_cmat_cmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_sub_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j,k;
  cmulti **Z=NULL;
  Z=libis_cmat_allocate_prec(l,n,libis_cmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_cset_c(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	libis_csub_mul_cc(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z-=A*B
      }
    }
  }
  libis_cmat_copy_cmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_cmat_free(l,n,Z);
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
 libis_cmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see libis_callocate_prec(), libis_cmat_get_prec_max(), libis_cdot_cc(), libis_cmul_cc(), libis_cadd_cc()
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
 libis_cmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see libis_callocate_prec(), libis_cmat_get_prec_max(), libis_cdot_cc(), libis_cmul_cc(), libis_cadd_cc()
 @endif
 */
void libis_cmat_rank1op(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a, cmulti **x, cmulti **y)
{
  int i,j;
  cmulti *value=NULL;
  value=libis_callocate_prec(libis_cmat_get_prec_max(m,n,B,LDB));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cdot_cc(value,y[j],x[i]);                     // value=conj(y[j])*x[i]
      libis_cmul_cc(value,a,value);                       // value=a*conj(y[j])*x[i]
      libis_cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),value); // B(i,j)=A(i,j)+a*x[i]*conj(y[j])
    }
  }
  value=libis_cmfree(value);
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Output matrix. All off-diagonal entries are set to zero.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_copy_cvec(m, n, A, LDA, a);
 @endcode
 @see libis_cset_c(), libis_cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_copy_cvec(m, n, A, LDA, a);
 @endcode
 @see libis_cset_c(), libis_cset_zero()
 @endif
 */
void libis_cmat_diag_copy_cvec(int m, int n, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cset_c(MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Output matrix. All off-diagonal entries are set to zero.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see libis_cset_r(), libis_cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see libis_cset_r(), libis_cset_zero()
 @endif
 */
void libis_cmat_diag_copy_rvec(int m, int n, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cset_r(MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Output matrix. All off-diagonal entries are set to zero.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_copy_c(m, n, A, LDA, a);
 @endcode
 @see libis_cset_c(), libis_cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_copy_c(m, n, A, LDA, a);
 @endcode
 @see libis_cset_c(), libis_cset_zero()
 @endif
 */
void libis_cmat_diag_copy_c(int m, int n, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cset_c(MAT(A,i,j,LDA),a); }
      else    { libis_cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Assign diagonal entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Output matrix. All off-diagonal entries are set to zero.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see libis_cset_r(), libis_cset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see libis_cset_r(), libis_cset_zero()
 @endif
 */
void libis_cmat_diag_copy_r(int m, int n, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cset_r(MAT(A,i,j,LDA),a); }
      else    { libis_cset_zero(MAT(A,i,j,LDA)); }
    }
  }
}


/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_add_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cc(), libis_cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_add_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cc(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_add_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_add_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cc(), libis_cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_add_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cc(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_add_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cadd_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cr(), libis_cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cr(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_add_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cadd_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cr(), libis_cset_c()
 @else
 @brief 対角要素に加算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_cadd_cr(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_add_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_cadd_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_sub_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cc(), libis_cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_sub_cvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cc(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_sub_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_csub_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_sub_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cc(), libis_cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_sub_c(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cc(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_sub_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_csub_cc(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Vector of length min(m,n).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cr(), libis_cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cr(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_sub_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_csub_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix. Copy the off-diagonal entries from A.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cr(), libis_cset_c()
 @else
 @brief 対角要素から減算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 出力行列。対角以外の要素は A からコピーする。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_csub_cr(), libis_cset_c()
 @endif
 */
void libis_cmat_diag_sub_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_csub_cr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_cset_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat_div_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat_div_cmat_cmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat_div_cmat_cmat(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat_div_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat_div_cscalar_cmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat_div_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti *a, cmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cdiv_cc(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat_div_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat_div_cmat_cscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat_div_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cdiv_cc(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 @warning If the solver reports failure, all output entries are set to NaN.
 @code{.c}
 libis_cmat_inv_cmat(n, B, LDB, A, LDA);
 @endcode
 @see libis_cmat_set_eye(), libis_csolve()
 @else
 @brief A B = I を解いて逆行列を計算。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 求解が失敗を報告した場合は結果の全要素を NaN にする。
 @code{.c}
 libis_cmat_inv_cmat(n, B, LDB, A, LDA);
 @endcode
 @see libis_cmat_set_eye(), libis_csolve()
 @endif
 */
void libis_cmat_inv_cmat(int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int info;
  if(n<=0) return;
  libis_cmat_set_eye(n,n,B,LDB);
  libis_csolve(n,n,B,LDB,A,LDA,&info);
  if(info!=0) libis_cmat_set_nan(n,n,B,LDB);
}

/**
 @if en
 @brief Compute B = A^p by repeated squaring, including INT_MIN.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] p Integer exponent. For p < 0 supply an invertible matrix.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning The solver status is not returned. Check nonsingularity before inversion.
 @code{.c}
 libis_cmat_mpow_cmat_iscalar(n, B, LDB, A, LDA, p);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cmat_inv_cmat(), libis_cmat_set_eye(), libis_cmat_copy_cmat()
 @else
 @brief 反復二乗法で行列の整数乗 B = A^p を計算する。INT_MIN も指定可能。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] p 整数指数。負なら正則行列を渡す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 求解の状態値を返さないため逆行列の計算前に正則性を確認する。
 @code{.c}
 libis_cmat_mpow_cmat_iscalar(n, B, LDB, A, LDA, p);
 @endcode
 @see libis_cmat_allocate_prec(), libis_cmat_get_prec_max(), libis_cmat_inv_cmat(), libis_cmat_set_eye(), libis_cmat_copy_cmat()
 @endif
 */
void libis_cmat_mpow_cmat_iscalar(int n, cmulti **B, int LDB, cmulti **A, int LDA, int p)
{
  unsigned int e=p<0 ? 0u-(unsigned int)p : (unsigned int)p;
  int have_result=0;
  cmulti **base;
  if(!e){ libis_cmat_set_eye(n,n,B,LDB); return; }
  base=libis_cmat_allocate_prec(n,n,libis_cmat_get_prec_max(n,n,B,LDB));
  if(p<0) libis_cmat_inv_cmat(n,base,n,A,LDA);
  else libis_cmat_copy_cmat(n,n,base,n,A,LDA);
  /* The multiplication routine stages its result before writing it back. */
  while(e){
    if(e&1u){
      if(have_result) libis_cmat_mmul_cmat_cmat(n,n,n,B,LDB,B,LDB,base,n);
      else libis_cmat_copy_cmat(n,n,B,LDB,base,n);
      have_result=1;
    }
    e>>=1;
    if(e) libis_cmat_mmul_cmat_cmat(n,n,n,base,n,base,n,base,n);
  }
  libis_cmat_free(n,n,base);
}

/**
 @if en
 @brief Absolute value. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rabs_c().
 @code{.c}
 libis_rmat_abs_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs_c()
 @else
 @brief 絶対値。`0 <= j < n, 0 <= i < m` の各添字で `libis_rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rabs_c() に従う。
 @code{.c}
 libis_rmat_abs_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs_c()
 @endif
 */
void libis_rmat_abs_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rarg_c().
 @code{.c}
 libis_rmat_arg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rarg_c()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rarg_c() に従う。
 @code{.c}
 libis_rmat_arg_cmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rarg_c()
 @endif
 */
void libis_rmat_arg_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rarg_c(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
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
 libis_cvec_sum_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_csum_cvec()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sum_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_csum_cvec()
 @endif
 */
void libis_cvec_sum_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_csum_cvec(B[j],m,&COL(A,j,LDA)); }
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
 libis_cvec_max_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_cmax_cvec()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_max_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_cmax_cvec()
 @endif
 */
void libis_cvec_max_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_cmax_cvec(B[j],m,&COL(A,j,LDA)); }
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
 libis_cvec_min_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_cmin_cvec()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_min_cmat(m, n, B, A, LDA);
 @endcode
 @see libis_cmin_cvec()
 @endif
 */
void libis_cvec_min_cmat(int m, int n, cmulti **B, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_cmin_cvec(B[j],m,&COL(A,j,LDA)); }
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] m Positive row count.
 @param[in] n Positive column count.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 正の行数。
 @param[in] n 正の列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_cmat_max_abs(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,MAT(A,0,0,LDA));  // value=abs(A[0,0])^2
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs2_c(a,MAT(A,i,j,LDA));  // a=abs(A[i,j])^2
      if(libis_gt_rr(a,value)){            // a>value
	libis_rset_r(value,a);         // value=a
      }
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);            // free
}

/**
 @if en
 @brief Maximum absolute component.
 @param[out] value Result storage for value.
 @param[in] m Positive row count.
 @param[in] n Positive column count.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_max_absc(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 成分別絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 正の行数。
 @param[in] n 正の列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_max_absc(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_cmat_max_absc(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs_r(value,C_R(MAT(A,0,0,LDA)));
  libis_rabs_r(a,C_I(MAT(A,0,0,LDA)));
  if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs_r(a,C_R(MAT(A,i,j,LDA)));
      if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
      libis_rabs_r(a,C_I(MAT(A,i,j,LDA)));
      if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
    }
  }
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] m Positive row count.
 @param[in] n Positive column count.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] m 正の行数。
 @param[in] n 正の列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_cmat_min_abs(rmulti *value, int m, int n, cmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,MAT(A,0,0,LDA));  // value=abs(A[0,0])^2
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs2_c(a,MAT(A,i,j,LDA));    // a=abs(A[i,j])^2
      if(libis_lt_rr(a,value)){ // a<value
	libis_rset_r(value,a); // value=a
      }
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);         // free
}

/**
 @if en
 @brief Normalize each column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix of size m by n. Initialize every entry before use.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input matrix. Supply nonzero columns of positive length.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cvec_normalize_cvec()
 @else
 @brief 各列を正規化。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B m 行 n 列の出力行列。各要素を初期化して渡す。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力行列。各列は長さが正の非零ベクトルとする。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cvec_normalize_cvec()
 @endif
 */
void libis_cmat_cols_normalize(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_cvec_normalize_cvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
  }
}

/**
 @if en
 @brief Normalize column directions and signs.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Output matrix of size m by n. Initialize every entry before use.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input matrix. Supply nonzero columns of positive length.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cvec_normalize_sgn_cvec()
 @else
 @brief 列の方向と符号を正規化。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B m 行 n 列の出力行列。各要素を初期化して渡す。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力行列。各列は長さが正の非零ベクトルとする。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_cvec_normalize_sgn_cvec()
 @endif
 */
void libis_cmat_cols_normalize_sgn(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_cvec_normalize_sgn_cvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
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
 libis_cmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rmax_abs_sub_cvec_cvec()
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
 libis_cmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rmax_abs_sub_cvec_cvec()
 @endif
 */
void libis_cmat_cols_max_abs_sub(rmulti **x, int m, int n, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    libis_rmax_abs_sub_cvec_cvec(x[j],m,&COL(A,j,LDA),&COL(B,j,LDB));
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
 libis_cmat_cols_max_abs_sub_cvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_rmax_abs_sub_cvec_cvec()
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
 libis_cmat_cols_max_abs_sub_cvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_rmax_abs_sub_cvec_cvec()
 @endif
 */
void libis_cmat_cols_max_abs_sub_cvec(rmulti **y, int m, int n, cmulti **A, int LDA, cmulti **x)
{
  int j;
  for(j=0; j<n; j++){
    libis_rmax_abs_sub_cvec_cvec(y[j],m,&COL(A,j,LDA),x);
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
 @param[in] k Number of rows of B.
 @param[in] l Number of columns of B.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return First nonzero comparison in the common rectangle, traversed by columns. Break ties by row count, then column count. Return zero for equality.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief 格納順に要素を比較。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k B の行数。
 @param[in] l B の列数。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 共通の矩形部分を列ごとに調べ、最初の非零の比較結果を返す。同じなら行数、次に列数を比較し、一致すれば 0 を返す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_cmat_cmp(int m, int n, cmulti **A, int LDA, int k, int l, cmulti **B, int LDB)
{
  int i,j,value;
  for(j=0; j<MIN2(n,l); j++){
    for(i=0; i<MIN2(m,k); i++){
      value=libis_cmp_cc(MAT(A,i,j,LDA),MAT(B,i,j,LDB));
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
 @param[in] f List of rows. Missing entries or invalid rows give NaN.
 @param[in] l Number of coordinates in x.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_cvec_func(), libis_cset_nan()
 @else
 @brief 式リストを行列形式で評価。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] f 各行を並べたリスト。要素がない場合や行がリストでない場合は NaN とする。
 @param[in] l x の座標数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_cvec_func(), libis_cset_nan()
 @endif
 */
void libis_cmat_func_list2(int m, int n, cmulti **A, int LDA, func_t *f, int l, cmulti **x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(libis_func_is_list(f) && i<libis_func_asize(f) && libis_func_is_list(libis_func_aget(f,i)) && j<libis_func_asize(libis_func_aget(f,i))){
	libis_cvec_func(MAT(A,i,j,LDA),libis_func_aget(libis_func_aget(f,i),j),l,x);
      }else{ libis_cset_nan(MAT(A,i,j,LDA)); }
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
 libis_rvec_cols_angle_deg_cmat(angle, m, n, A, LDA);
 @endcode
 @see libis_rdeg_angle_cvec_cvec()
 @else
 @brief 全 n(n−1)/2 組の列間角度を度単位で計算。
 @param[out] angle 結果 angle の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_cols_angle_deg_cmat(angle, m, n, A, LDA);
 @endcode
 @see libis_rdeg_angle_cvec_cvec()
 @endif
 */
void libis_rvec_cols_angle_deg_cmat(rmulti **angle, int m, int n, cmulti **A, int LDA)
{
  int i,j,k=0;
  for(i=0; i<n; i++){
    for(j=i+1; j<n; j++){
      libis_rdeg_angle_cvec_cvec(angle[k++],m,&COL(A,i,LDA),&COL(A,j,LDA));
    }
  }
}

/** @} */

//EOF
