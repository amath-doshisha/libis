/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<ctype.h>
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_svec.h"
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_dmat.h"
#include"is_rvec.h"
#include"is_rsolve.h"
#include"is_func.h"

#include "libis_storage.h"

/**
 @file  rmat.c
 @brief 多倍長精度実数型rmultiの行列に関する関数の定義
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
 */

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name rmulti型の行列の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate LDA*n real pointers and their NaN values at default precision.
 @param[in] LDA Column stride in elements, including padding.
 @param[in] n Number of columns.
 @return Owned storage for positive dimensions. Release with libis_rmat_free() using the same dimensions.
 A zero-size allocation may return NULL. Use nonnegative sizes with a product fitting int. Allocation failure invokes LIBIS_FAIL. No rounding.
 @see MPFR mpfr_init2 and samples/c/solve.c.
 @code{.c}
 rmulti ** result = libis_rmat_allocate(LDA, n);
 @endcode
 @else
 @brief  既定精度の NaN で初期化した LDA*n 個の実数とポインタ配列を確保する。
 @param[in] LDA 余白を含む列間隔。単位は要素。
 @param[in] n 列数。
 @return 既定精度の NaN を LDA*n 個持つ領域。同じ寸法で libis_rmat_free() を呼ぶ。
 寸法は非負で要素数は int に収まること。要素数が 0 の場合は NULL を返すことがある。確保失敗は LIBIS_FAIL。丸めなし。MPFR の mpfr_init2 と samples/c/solve.c 参照。
 @code{.c}
 rmulti ** result = libis_rmat_allocate(LDA, n);
 @endcode
 @endif
 */
rmulti **libis_rmat_allocate(int LDA, int n)
{
  return libis_rvec_allocate(libis_count(LDA,n));
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat_free() using the same dimensions.
 @details Initialize all components to NaN. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 rmulti ** result = libis_rmat_allocate_prec(LDA, n, prec);
 @endcode
 @see rmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat_free() を呼んで解放する。
 @details 全成分を NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 rmulti ** result = libis_rmat_allocate_prec(LDA, n, prec);
 @endcode
 @see rmat.c
 @endif
 */
rmulti **libis_rmat_allocate_prec(int LDA, int n, int prec)
{
  return libis_rvec_allocate_prec(libis_count(LDA,n),prec);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Number of columns.
 @param[in] B Input B.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rmat_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rmat_allocate_clone(LDB, n, B);
 @endcode
 @see rmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 列数。
 @param[in] B 入力 B。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rmat_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rmat_allocate_clone(LDB, n, B);
 @endcode
 @see rmat.c
 @endif
 */
rmulti **libis_rmat_allocate_clone(int LDB, int n, rmulti **B)
{
  return libis_rvec_allocate_clone_rvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Release all LDA*n entries and the pointer array.
 @param[in] LDA Column stride in elements, including padding.
 @param[in] n Number of columns.
 @param[in] A Original allocation or NULL. Use the original dimensions.
 @return NULL. All aliases become invalid. No rounding.
 @see libis_rmfree(), MPFR mpfr_clear and samples/c/solve.c.
 @code{.c}
 rmulti ** result = libis_rmat_free(LDA, n, A);
 @endcode
 @else
 @brief   LDA*n 個の要素とポインタ配列を解放する。
 @param[in] LDA 余白を含む列間隔。単位は要素。
 @param[in] n 列数。
 @param[in] A 確保時の領域または NULL。寸法は確保時と同じ値を使う。
 @return NULL。全ての別名も無効になる。丸めなし。MPFR の mpfr_clear と samples/c/solve.c 参照。
 @code{.c}
 rmulti ** result = libis_rmat_free(LDA, n, A);
 @endcode
 @endif
 */
rmulti **libis_rmat_free(int LDA, int n, rmulti **A)
{
  int i,j;
  if(A==NULL) return NULL;
  for(j=0; j<n; j++){
    for(i=0; i<LDA; i++){
      MAT(A,i,j,LDA)=libis_rmfree(MAT(A,i,j,LDA));
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rround(MAT(A,i,j,LDA),prec)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rround().
 @code{.c}
 libis_rmat_round(m, n, A, LDA, prec);
 @endcode
 @see libis_rround()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rround(MAT(A,i,j,LDA),prec)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rround() に従う。
 @code{.c}
 libis_rmat_round(m, n, A, LDA, prec);
 @endcode
 @see libis_rround()
 @endif
 */
void libis_rmat_round(int m, int n, rmulti **A, int LDA, int prec)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rround(MAT(A,i,j,LDA),prec);
    }
  }
}


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat_clone(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `libis_rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rclone_r(). A is m by n and B is n by m.
 @code{.c}
 libis_rmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `libis_rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_rmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rmat_clone_t(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Clone selected columns with their precisions.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmat_clone_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_rvec_clone_rvec()
 @else
 @brief 指定列を精度ごと複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_clone_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_rvec_clone_rvec()
 @endif
 */
void libis_rmat_clone_col_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    libis_rvec_clone_rvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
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
 libis_rmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rvec_swap()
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
 libis_rmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rvec_swap()
 @endif
 */
void libis_rmat_swap(int m, int n, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    libis_rvec_swap(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型の行列の型変換に関する関数 */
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
 libis_rmat_get_s(m, n, B, LDB, A, LDA, format, digits);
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
 libis_rmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_rmat_get_s(int m, int n, char **B, int LDB, rmulti **A, int LDA, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  if(!format || !strchr("aAeEfFgG",format)) format='g';
  if(digits<0) digits=6;
  LIBIS_FORMAT(f,"%%-.%dR%c",digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,MAT(A,i,j,LDA));
      MAT(B,i,j,LDB)=libis_char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型の行列のメンバ変数に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=libis_rget_prec(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rget_prec().
 @code{.c}
 libis_rmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_rget_prec()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=libis_rget_prec(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rget_prec() に従う。
 @code{.c}
 libis_rmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_rget_prec()
 @endif
 */
void libis_rmat_get_prec(int m, int n, int *P, int LDP, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=libis_rget_prec(MAT(A,i,j,LDA));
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
 int result = libis_rmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see libis_rget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 最大の要素精度（ビット）。空の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see libis_rget_prec()
 @endif
 */
int libis_rmat_get_prec_max(int m, int n, rmulti **A, int LDA)
{
  int i,j,p,value=0;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=libis_rget_prec(MAT(A,i,j,LDA));
      if(p>value){ value=p; }
    }
  }
  return value;
}


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=libis_rget_exp(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rget_exp().
 @code{.c}
 libis_rmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_rget_exp()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=libis_rget_exp(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rget_exp() に従う。
 @code{.c}
 libis_rmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see libis_rget_exp()
 @endif
 */
void libis_rmat_get_exp(int m, int n, int *P, int LDP, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=libis_rget_exp(MAT(A,i,j,LDA));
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
 int result = libis_rmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see libis_rget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 各要素の指数の最大値。m または n が 0 の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see libis_rget_exp()
 @endif
 */
int libis_rmat_get_exp_max(int m, int n, rmulti **A, int LDA)
{
  if(m<=0 || n<=0) return 0;
  int value,p,i=0,j=0;
  value=libis_rget_exp(MAT(A,i,j,LDA));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=libis_rget_exp(MAT(A,i,j,LDA));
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
 int result = libis_rmat_is_number(m, n, A, LDA);
 @endcode
 @see libis_ris_number()
 @else
 @brief 全要素の数値判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_is_number(m, n, A, LDA);
 @endcode
 @see libis_ris_number()
 @endif
 */
int libis_rmat_is_number(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!libis_ris_number(MAT(A,i,j,LDA))){ return 0; }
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
 int result = libis_rmat_has_nan(m, n, A, LDA);
 @endcode
 @see libis_ris_nan()
 @else
 @brief NaN を検出。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_has_nan(m, n, A, LDA);
 @endcode
 @see libis_ris_nan()
 @endif
 */
int libis_rmat_has_nan(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(libis_ris_nan(MAT(A,i,j,LDA))){ return 1; }
    }
  }
  return 0;
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型の行列の入出力に関する関数 */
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
 libis_rmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_rmat_get_s(), libis_smat_print(), libis_svec_free()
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
 libis_rmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_rmat_get_s(), libis_smat_print(), libis_svec_free()
 @endif
 */
void libis_rmat_print(int m, int n, rmulti **A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(libis_count(m,n));
  libis_rmat_get_s(m,n,s,m,A,LDA,format,digits);
  libis_smat_print(m,n,s,m,name);
  s=libis_svec_free(libis_count(m,n),s);
}

/**
 @if en
 @brief Write zero-based row and column indices followed by the value, one element per line in column-major order.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rmat_save(m, n, A, LDA, digits, "%s", "matrix.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 列優先順に 1 行 1 要素で、0 始まりの行番号、列番号、値を書き出す。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rmat_save(m, n, A, LDA, digits, "%s", "matrix.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_rmat_save(int m, int n, rmulti **A, int LDA, int digits, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  char gmpfmt[128];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%d\t%%d\t%%.%dRe\n",digits);
  if(A!=NULL){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	if(mpfr_fprintf(fid,gmpfmt,i,j,MAT(A,i,j,LDA))<0){ ERROR_AT; LIBIS_FAIL(); }
      }
    }
  }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Read m*n values in column-major order. Read whitespace-delimited tokens using libis_rset_s(). Do not include index columns.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rmat_load(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see libis_rset_s()
 @else
 @brief 列優先で m*n 個の値を読み込む。空白で区切られた各値を libis_rset_s() に渡す。添字列は含めないこと。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rmat_load(m, n, A, LDA, "%s", "matrix.txt");
 @endcode
 @see libis_rset_s()
 @endif
 */
void libis_rmat_load(int m, int n, rmulti **A, int LDA, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  char str[100000];
  // file name
  va_start(argp,fmt);
  int len=vsnprintf(fname,sizeof(fname),fmt,argp);
  va_end(argp);
  if(len<0 || (size_t)len>=sizeof(fname)){ ERROR_EXIT("Invalid file name format: %s\n",fmt); }
  // open file
  if((fid=fopen(fname,"r"))==0){ ERROR_EXIT("Cannot open file: %s\n",fname); }
  // real
  for(j=0;j<n;j++){
    for(i=0;i<m;i++){
      if(fscanf(fid,"%99999s",str)!=1 || (!isspace(fgetc(fid)) && !feof(fid))){
        ERROR_EXIT("Missing or oversized numeric token: %s\n",fname);
      }
      libis_rset_s(MAT(A,i,j,LDA),str);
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
 libis_rmat_bin_save(m, n, A, LDA, "%s", "data.bin");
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
 libis_rmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_rmat_bin_save(int m, int n, rmulti **A, int LDA, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'r',1,m,n,A,LDA)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] m Dimension read from file.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_rmat_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL. Pass distinct dimension pointers. The result has leading dimension m.
 @code{.c}
 rmulti ** result = libis_rmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_rmat_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。 寸法の格納先は別々に渡す。結果の列間隔は m。
 @code{.c}
 rmulti ** result = libis_rmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
rmulti **libis_rmat_bin_load(int *m, int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  void *out;
  if(libis_binary_load(path,'r',1,m,n,&out)==2) LIBIS_FAIL();
  return out;
}


/** @} */

/////////////////////////////////////////////////////////

/** @name rmulti型の行列の値の設定に関する関数 */


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_nan(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_nan().
 @code{.c}
 libis_rmat_set_nan(m, n, A, LDA);
 @endcode
 @see libis_rset_nan()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rset_nan(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_nan() に従う。
 @code{.c}
 libis_rmat_set_nan(m, n, A, LDA);
 @endcode
 @see libis_rset_nan()
 @endif
 */
void libis_rmat_set_nan(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_nan(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_s().
 @code{.c}
 libis_rmat_set_s(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_s()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_s() に従う。
 @code{.c}
 libis_rmat_set_s(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_s()
 @endif
 */
void libis_rmat_set_s(int m, int n, rmulti **B, int LDB, char **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat_set_d(int m, int n, rmulti **B, int LDB, const double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_d()
 @else
 @brief 実部だけを取り出す。`0 <= j < n, 0 <= i < m` の各添字で `libis_rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat_set_z(int m, int n, rmulti **B, int LDB, const dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_d(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_rset_d(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat_set_all_d(int m, int n, rmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_d(MAT(A,i,j,LDA),a);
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
 libis_rmat_set_zeros(m, n, A, LDA);
 @endcode
 @see libis_rmat_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_set_zeros(m, n, A, LDA);
 @endcode
 @see libis_rmat_set_all_d()
 @endif
 */
void libis_rmat_set_zeros(int m, int n, rmulti **A, int LDA)
{
  libis_rmat_set_all_d(m,n,A,LDA,0);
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
 libis_rmat_set_ones(m, n, A, LDA);
 @endcode
 @see libis_rmat_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_set_ones(m, n, A, LDA);
 @endcode
 @see libis_rmat_set_all_d()
 @endif
 */
void libis_rmat_set_ones(int m, int n, rmulti **A, int LDA)
{
  libis_rmat_set_all_d(m,n,A,LDA,1);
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
 libis_rmat_set_eye(m, n, A, LDA);
 @endcode
 @see libis_rset_d()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_set_eye(m, n, A, LDA);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat_set_eye(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rset_d(MAT(A,i,j,LDA),1); }
      else    { libis_rset_d(MAT(A,i,j,LDA),0); }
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
 libis_rmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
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
 libis_rmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
 @endif
 */
void libis_rmat_set_rand(int m, int n, rmulti **A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_rand(MAT(A,i,j,LDA));
      libis_rmul_rd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),a);
      libis_radd_rd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),b);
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
 libis_rmat_set_diag_r(m, n, A, LDA, a, offset);
 @endcode
 @see libis_rset_r()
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
 libis_rmat_set_diag_r(m, n, A, LDA, a, offset);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_set_diag_r(int m, int n, rmulti **A, int LDA, rmulti *a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    libis_rset_r(MAT(A,i,j,LDA),a);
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
 libis_rmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see libis_rset_d()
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
 libis_rmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rmat_set_diag_d(int m, int n, rmulti **A, int LDA, double a, int offset)
{
  int i,j;
  if(m<=0 || n<=0 || offset<=-m || offset>=n) return;
  i=offset<0 ? -offset : 0;
  j=offset>0 ? offset : 0;
  for(;i<m && j<n;i++,j++){
    libis_rset_d(MAT(A,i,j,LDA),a);
  }
}




////////////////////////////////////////////////////////////////////////


/** @name rmulti型の行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=libis_rget_d(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_rmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=libis_rget_d(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_rmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_rmat_get_d(int m, int n, double *B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=libis_rget_d(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(B,i,j,LDB),libis_rget_d(MAT(A,i,j,LDA)),0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_rmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(B,i,j,LDB),libis_rget_d(MAT(A,i,j,LDA)),0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_rmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_rmat_get_z(int m, int n, dcomplex *B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(B,i,j,LDB),libis_rget_d(MAT(A,i,j,LDA)),0);
    }
  }
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型の行列の要素の配置に関する関数 */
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
 libis_rmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_rvec_swap()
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
 libis_rmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see libis_rvec_swap()
 @endif
 */
void libis_rmat_swap_columns(int m, int n, rmulti **A, int LDA, int k, int l)
{
  if(k>=0 && l>=0 && k<n && l<n && k!=l){
    libis_rvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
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
 libis_rmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rvec_swap(), libis_rmat_swap(), libis_rmat_free()
 @else
 @brief I に従って列を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 0 から n−1 までの置換。出力の列 j に入力の列 I[j] を移す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rvec_swap(), libis_rmat_swap(), libis_rmat_free()
 @endif
 */
void libis_rmat_swap_index(int m, int n, rmulti **A, int LDA, const int *I)
{
  int j,LDB;
  rmulti **B=NULL;
  LDB=m; B=libis_rmat_allocate_prec(LDB,n,53);
  for(j=0; j<n; j++){ libis_rvec_swap(m,&COL(B,j,LDB),&COL(A,I[j],LDA)); }
  libis_rmat_swap(m,n,A,LDA,B,LDB);
  B=libis_rmat_free(LDB,n,B);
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
 libis_rmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see libis_rswap()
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
 libis_rmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_rmat_swap_rows(int m, int n, rmulti **A, int LDA, int k, int l)
{
  int j;
  if(k>=0 && l>=0 && k<m && l<m){
    for(j=0; j<n; j++){
      libis_rswap(MAT(A,k,j,LDA),MAT(A,l,j,LDA));
    }
  }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型の行列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_copy_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `libis_rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rset_r(). A is m by n and B is n by m.
 @code{.c}
 libis_rmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `libis_rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 libis_rmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_transpose_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      libis_rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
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
 libis_rmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_rvec_copy_rvec()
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
 libis_rmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see libis_rvec_copy_rvec()
 @endif
 */
void libis_rmat_copy_col_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    libis_rvec_copy_rvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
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
 libis_rmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_rset_r()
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
 libis_rmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_copy_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ libis_rset_r(MAT(B,i,j,LDB),MAT(A,I[i],J[j],LDA)); }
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
 libis_rmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_rset_r()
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
 libis_rmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat_index_copy(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ libis_rset_r(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rneg_r().
 @code{.c}
 libis_rmat_neg_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rneg_r()
 @else
 @brief 符号反転。`0 <= j < n, 0 <= i < m` の各添字で `libis_rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rneg_r() に従う。
 @code{.c}
 libis_rmat_neg_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rneg_r()
 @endif
 */
void libis_rmat_neg_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rabs_r().
 @code{.c}
 libis_rmat_abs_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs_r()
 @else
 @brief 絶対値。`0 <= j < n, 0 <= i < m` の各添字で `libis_rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rabs_r() に従う。
 @code{.c}
 libis_rmat_abs_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rabs_r()
 @endif
 */
void libis_rmat_abs_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}


/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rmat_add_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rmat_add_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rmat_add_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rmat_add_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rmat_add_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rmat_add_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat_sub_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat_sub_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat_sub_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat_sub_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat_sub_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat_sub_rscalar_rmat(int m, int n, rmulti **C, int LDC, rmulti *a, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rmat_sub_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rmat_sub_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rmat_sub_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rmat_mul_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rmat_mul_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rmat_mul_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rmat_mul_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rmat_mul_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rmat_mul_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rmul_rd().
 @code{.c}
 libis_rmat_mul_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rmul_rd() に従う。
 @code{.c}
 libis_rmat_mul_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_rmat_mul_rmat_dscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 libis_rmat_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_zero(), libis_radd_mul_rr(), libis_rmat_copy_rmat()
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
 libis_rmat_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_zero(), libis_radd_mul_rr(), libis_rmat_copy_rmat()
 @endif
 */
void libis_rmat_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=libis_rmat_allocate_prec(l,n,libis_rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_rset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        libis_radd_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // accumulate A(i,k)*B(k,j) into Z(i,j)
      }
    }
  }
  libis_rmat_copy_rmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_rmat_free(l,n,Z);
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
 libis_rmat_add_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_r(), libis_radd_mul_rr(), libis_rmat_copy_rmat()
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
 libis_rmat_add_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_r(), libis_radd_mul_rr(), libis_rmat_copy_rmat()
 @endif
 */
void libis_rmat_add_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=libis_rmat_allocate_prec(l,n,libis_rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_rset_r(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	libis_radd_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z+=A*B
      }
    }
  }
  libis_rmat_copy_rmat(l,n,C,LDC,Z,l); // C=Z
  Z=libis_rmat_free(l,n,Z);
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
 libis_rmat_sub_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_r(), libis_rsub_mul_rr(), libis_rmat_copy_rmat()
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
 libis_rmat_sub_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rset_r(), libis_rsub_mul_rr(), libis_rmat_copy_rmat()
 @endif
 */
void libis_rmat_sub_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=libis_rmat_allocate_prec(l,n,libis_rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_rset_r(MAT(Z,i,j,l),MAT(C,i,j,LDC));
      for(k=0; k<m; k++){
	libis_rsub_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB));
      }
    }
  }
  libis_rmat_copy_rmat(l,n,C,LDC,Z,l);
  Z=libis_rmat_free(l,n,Z);
}

/**
 @if en
 @brief Rank-one update `B = A + a x y^T`.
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
 libis_rmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_rmat_get_prec_max(), libis_rmul_rr(), libis_radd_rr(), libis_rmfree()
 @else
 @brief 階数 1 の更新 `B = A + a x y^T`。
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
 libis_rmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_rmat_get_prec_max(), libis_rmul_rr(), libis_radd_rr(), libis_rmfree()
 @endif
 */
void libis_rmat_rank1op(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a, rmulti **x, rmulti **y)
{
  int i,j;
  rmulti *value=NULL;
  value=libis_rallocate_prec(libis_rmat_get_prec_max(m,n,B,LDB));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rmul_rr(value,x[i],y[j]);                     // value=x[i]*y[j]
      libis_rmul_rr(value,a,value);                       // value=a*x[i]*y[j]
      libis_radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),value); // B(i,j)=A(i,j)+a*x[i]*y[j]
    }
  }
  value=libis_rmfree(value);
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
 libis_rmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see libis_rset_r(), libis_rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 長さ min(m,n) のベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see libis_rset_r(), libis_rset_zero()
 @endif
 */
void libis_rmat_diag_copy_rvec(int m, int n, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rset_r(MAT(A,i,j,LDA),a[i]); }
      else    { libis_rset_zero(MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see libis_rset_r(), libis_rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see libis_rset_r(), libis_rset_zero()
 @endif
 */
void libis_rmat_diag_copy_r(int m, int n, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rset_r(MAT(A,i,j,LDA),a); }
      else    { libis_rset_zero(MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_copy_d(m, n, A, LDA, a);
 @endcode
 @see libis_rset_d(), libis_rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 出力行列。対角以外の要素はすべて 0 にする。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_diag_copy_d(m, n, A, LDA, a);
 @endcode
 @see libis_rset_d(), libis_rset_zero()
 @endif
 */
void libis_rmat_diag_copy_d(int m, int n, rmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rset_d(MAT(A,i,j,LDA),a); }
      else    { libis_rset_zero(MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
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
 libis_rmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_diag_add_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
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
 libis_rmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_diag_add_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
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
 libis_rmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_diag_sub_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rsub_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 libis_rmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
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
 libis_rmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_diag_sub_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ libis_rsub_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { libis_rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 libis_rvec_sum_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rsum_rvec()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_sum_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rsum_rvec()
 @endif
 */
void libis_rvec_sum_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_rsum_rvec(B[j],m,&COL(A,j,LDA)); }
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
 libis_rvec_max_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rmax_rvec()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_max_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rmax_rvec()
 @endif
 */
void libis_rvec_max_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_rmax_rvec(B[j],m,&COL(A,j,LDA)); }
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
 libis_rvec_min_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rmin_rvec()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_min_rmat(m, n, B, A, LDA);
 @endcode
 @see libis_rmin_rvec()
 @endif
 */
void libis_rvec_min_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_rmin_rvec(B[j],m,&COL(A,j,LDA)); }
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
 libis_rmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 正の行数。
 @param[in] n 正の列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_max_abs(rmulti *value, int m, int n, rmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs_r(value,MAT(A,0,0,LDA));  // value=abs(A[0,0])
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs_r(a,MAT(A,i,j,LDA));  // a=abs(A[i,j])
      if(libis_gt_rr(a,value)){            // a>value
	libis_rset_r(value,a);         // value=a
      }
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
 libis_rmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] m 正の行数。
 @param[in] n 正の列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_rmat_min_abs(rmulti *value, int m, int n, rmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs_r(value,MAT(A,0,0,LDA));  // value=abs(A[0,0])
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rabs_r(a,MAT(A,i,j,LDA));    // a=abs(A[i,j])
      if(libis_lt_rr(a,value)){ // a<value
	libis_rset_r(value,a); // value=a
      }
    }
  }
  a=libis_rmfree(a);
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
 libis_rmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rmax_abs_sub_rvec_rvec()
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
 libis_rmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see libis_rmax_abs_sub_rvec_rvec()
 @endif
 */
void libis_rmat_cols_max_abs_sub(rmulti **x, int m, int n, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    libis_rmax_abs_sub_rvec_rvec(x[j],m,&COL(A,j,LDA),&COL(B,j,LDB));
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
 libis_rmat_cols_max_abs_sub_rvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_rmax_abs_sub_rvec_rvec()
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
 libis_rmat_cols_max_abs_sub_rvec(y, m, n, A, LDA, x);
 @endcode
 @see libis_rmax_abs_sub_rvec_rvec()
 @endif
 */
void libis_rmat_cols_max_abs_sub_rvec(rmulti **y, int m, int n, rmulti **A, int LDA, rmulti **x)
{
  int j;
  for(j=0; j<n; j++){
    libis_rmax_abs_sub_rvec_rvec(y[j],m,&COL(A,j,LDA),x);
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat_div_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat_div_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat_div_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat_div_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat_div_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat_div_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rmat_div_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rmat_div_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rmat_div_rscalar_rmat(int m, int n, rmulti **C, int LDC, rmulti *a, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `libis_rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_rdiv_rd().
 @code{.c}
 libis_rmat_div_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rdiv_rd()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `libis_rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_rdiv_rd() に従う。
 @code{.c}
 libis_rmat_div_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see libis_rdiv_rd()
 @endif
 */
void libis_rmat_div_rmat_dscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 libis_rmat_inv_rmat(n, B, LDB, A, LDA);
 @endcode
 @see libis_rmat_set_eye(), libis_rsolve()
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
 libis_rmat_inv_rmat(n, B, LDB, A, LDA);
 @endcode
 @see libis_rmat_set_eye(), libis_rsolve()
 @endif
 */
void libis_rmat_inv_rmat(int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int info;
  if(n<=0) return;
  libis_rmat_set_eye(n,n,B,LDB);
  libis_rsolve(n,n,B,LDB,A,LDA,&info);
  if(info!=0) libis_rmat_set_nan(n,n,B,LDB);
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
 libis_rmat_mpow_rmat_iscalar(n, B, LDB, A, LDA, p);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_inv_rmat(), libis_rmat_set_eye(), libis_rmat_copy_rmat()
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
 libis_rmat_mpow_rmat_iscalar(n, B, LDB, A, LDA, p);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_inv_rmat(), libis_rmat_set_eye(), libis_rmat_copy_rmat()
 @endif
 */
void libis_rmat_mpow_rmat_iscalar(int n, rmulti **B, int LDB, rmulti **A, int LDA, int p)
{
  unsigned int e=p<0 ? 0u-(unsigned int)p : (unsigned int)p;
  int have_result=0;
  rmulti **base;
  if(!e){ libis_rmat_set_eye(n,n,B,LDB); return; }
  base=libis_rmat_allocate_prec(n,n,libis_rmat_get_prec_max(n,n,B,LDB));
  if(p<0) libis_rmat_inv_rmat(n,base,n,A,LDA);
  else libis_rmat_copy_rmat(n,n,base,n,A,LDA);
  /* The multiplication routine stages its result before writing it back. */
  while(e){
    if(e&1u){
      if(have_result) libis_rmat_mmul_rmat_rmat(n,n,n,B,LDB,B,LDB,base,n);
      else libis_rmat_copy_rmat(n,n,B,LDB,base,n);
      have_result=1;
    }
    e>>=1;
    if(e) libis_rmat_mmul_rmat_rmat(n,n,n,base,n,base,n,base,n);
  }
  libis_rmat_free(n,n,base);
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
 libis_rmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rvec_normalize_rvec()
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
 libis_rmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rvec_normalize_rvec()
 @endif
 */
void libis_rmat_cols_normalize(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_rvec_normalize_rvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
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
 libis_rmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rvec_normalize_sgn_rvec()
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
 libis_rmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see libis_rvec_normalize_sgn_rvec()
 @endif
 */
void libis_rmat_cols_normalize_sgn(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    libis_rvec_normalize_sgn_rvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
  }
}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name rmulti型の行列の要素の比較に関する関数 */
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
 int result = libis_rmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see libis_cmp_rr()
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
 int result = libis_rmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_rmat_cmp(int m, int n, rmulti **A, int LDA, int k, int l, rmulti **B, int LDB)
{
  int i,j,value;
  for(j=0; j<MIN2(n,l); j++){
    for(i=0; i<MIN2(m,k); i++){
      value=libis_cmp_rr(MAT(A,i,j,LDA),MAT(B,i,j,LDB));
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

/** @name rmulti型の写像に関する関数 */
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
 libis_rmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_rvec_func(), libis_rset_nan()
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
 libis_rmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_rvec_func(), libis_rset_nan()
 @endif
 */
void libis_rmat_func_list2(int m, int n, rmulti **A, int LDA, func_t *f, int l, rmulti **x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(libis_func_is_list(f) && i<libis_func_asize(f) && libis_func_is_list(libis_func_aget(f,i)) && j<libis_func_asize(libis_func_aget(f,i))){
	libis_rvec_func(MAT(A,i,j,LDA),libis_func_aget(libis_func_aget(f,i),j),l,x);
      }else{ libis_rset_nan(MAT(A,i,j,LDA)); }
    }
  }
}

/** @} */



//EOF
