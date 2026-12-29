/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<ctype.h>
#include<stdio.h>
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
 @return Owned storage for positive dimensions. Release with rmat_free() using the same dimensions.
 Use positive sizes fitting int. Allocation failure invokes LIBIS_FAIL. No rounding.
 @see MPFR mpfr_init2 and samples/c/solve.c.
 @else
 @brief  rmulti型の行列の新規生成.
 @param[in] LDA 余白を含む列間隔。単位は要素。
 @param[in] n 列数。
 @return 既定精度の NaN を LDA*n 個持つ領域。同じ寸法で rmat_free() を呼ぶ。
 要素数は int に収まる正値。確保失敗は LIBIS_FAIL。丸めなし。MPFR の mpfr_init2 と samples/c/solve.c 参照。
 @endif
 */
rmulti **rmat_allocate(int LDA, int n)
{
  return rvec_allocate(libis_count(LDA,n));
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. Check for NULL and release with rmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `rvec_allocate_prec(libis_count(LDA,n),prec)`.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 rmulti ** result = rmat_allocate_prec(LDA, n, prec);
 @endcode
 @see rmat.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。NULL を確認し、rmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `rvec_allocate_prec(libis_count(LDA,n),prec)`。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 rmulti ** result = rmat_allocate_prec(LDA, n, prec);
 @endcode
 @see rmat.c
 @endif
 */
rmulti **rmat_allocate_prec(int LDA, int n, int prec)
{
  return rvec_allocate_prec(libis_count(LDA,n),prec);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] LDB Leading dimension in elements.
 @param[in] n Dimension n.
 @param[in] B Input B.
 @return Owned storage. Check for NULL and release with rmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Return expressions include `rvec_allocate_clone_rvec(libis_count(LDB,n),B)`.
 @code{.c}
 rmulti ** result = rmat_allocate_clone(LDB, n, B);
 @endcode
 @see rmat.c
 @else
 @brief 独立した複製を確保。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] n 寸法 n。
 @param[in] B 入力 B。
 @return 呼出側所有。NULL を確認し、rmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 戻り式の例は `rvec_allocate_clone_rvec(libis_count(LDB,n),B)`。
 @code{.c}
 rmulti ** result = rmat_allocate_clone(LDB, n, B);
 @endcode
 @see rmat.c
 @endif
 */
rmulti **rmat_allocate_clone(int LDB, int n, rmulti **B)
{
  return rvec_allocate_clone_rvec(libis_count(LDB,n),B);
}

/**
 @if en
 @brief Release all LDA*n entries and the pointer array.
 @param[in] LDA Column stride in elements, including padding.
 @param[in] n Number of columns.
 @param[in] A Original allocation or NULL. Use the original dimensions.
 @return NULL. All aliases become invalid. No rounding.
 @see rmfree(), MPFR mpfr_clear and samples/c/solve.c.
 @else
 @brief   rmulti型の行列の終了処理.
 @param[in] LDA 余白を含む列間隔。単位は要素。
 @param[in] n 列数。
 @param[in] A 確保時の領域または NULL。寸法は確保時と同じ値を使う。
 @return NULL。全ての別名も無効になる。丸めなし。MPFR の mpfr_clear と samples/c/solve.c 参照。
 @endif
 */
rmulti **rmat_free(int LDA, int n, rmulti **A)
{
  int i,j;
  if(A==NULL) return NULL;
  for(j=0; j<n; j++){
    for(i=0; i<LDA; i++){
      MAT(A,i,j,LDA)=rmfree(MAT(A,i,j,LDA));
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rround(MAT(A,i,j,LDA),prec)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rround().
 @code{.c}
 rmat_round(m, n, A, LDA, prec);
 @endcode
 @see rround()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rround(MAT(A,i,j,LDA),prec)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rround() に従う。
 @code{.c}
 rmat_round(m, n, A, LDA, prec);
 @endcode
 @see rround()
 @endif
 */
void rmat_round(int m, int n, rmulti **A, int LDA, int prec)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rround(MAT(A,i,j,LDA),prec);
    }
  }
}


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rmat_clone(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @endif
 */
void rmat_clone(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rclone_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rclone_r(). A is m by n and B is n by m.
 @code{.c}
 rmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rclone_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 rmat_clone_t(m, n, B, LDB, A, LDA);
 @endcode
 @see rclone_r()
 @endif
 */
void rmat_clone_t(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      rclone_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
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
 rmat_clone_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see rvec_clone_rvec()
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
 rmat_clone_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see rvec_clone_rvec()
 @endif
 */
void rmat_clone_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    rvec_clone_rvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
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
 rmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see rvec_swap()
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
 rmat_swap(m, n, A, LDA, B, LDB);
 @endcode
 @see rvec_swap()
 @endif
 */
void rmat_swap(int m, int n, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    rvec_swap(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型の行列の型変換に関する関数 */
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
 rmat_get_s(m, n, B, LDB, A, LDA, format, digits);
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
 rmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see char_renew()
 @endif
 */
void rmat_get_s(int m, int n, char **B, int LDB, rmulti **A, int LDA, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  LIBIS_FORMAT(f,"%%-.%dR%c",digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,MAT(A,i,j,LDA));
      MAT(B,i,j,LDB)=char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型の行列のメンバ変数に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=rget_prec(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rget_prec().
 @code{.c}
 rmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see rget_prec()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=rget_prec(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rget_prec() に従う。
 @code{.c}
 rmat_get_prec(m, n, P, LDP, A, LDA);
 @endcode
 @see rget_prec()
 @endif
 */
void rmat_get_prec(int m, int n, int *P, int LDP, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=rget_prec(MAT(A,i,j,LDA));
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
 int result = rmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see rget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 仮数精度の最大値（ビット）（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = rmat_get_prec_max(m, n, A, LDA);
 @endcode
 @see rget_prec()
 @endif
 */
int rmat_get_prec_max(int m, int n, rmulti **A, int LDA)
{
  int i,j,p,value=0;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=rget_prec(MAT(A,i,j,LDA));
      if(p>value){ value=p; }
    }
  }
  return value;
}


/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(P,i,j,LDP)=rget_exp(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rget_exp().
 @code{.c}
 rmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see rget_exp()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(P,i,j,LDP)=rget_exp(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rget_exp() に従う。
 @code{.c}
 rmat_get_exp(m, n, P, LDP, A, LDA);
 @endcode
 @see rget_exp()
 @endif
 */
void rmat_get_exp(int m, int n, int *P, int LDP, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(P,i,j,LDP)=rget_exp(MAT(A,i,j,LDA));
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
 int result = rmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see rget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 要素の指数の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = rmat_get_exp_max(m, n, A, LDA);
 @endcode
 @see rget_exp()
 @endif
 */
int rmat_get_exp_max(int m, int n, rmulti **A, int LDA)
{
  int value,p,i=0,j=0;
  value=rget_exp(MAT(A,i,j,LDA));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      p=rget_exp(MAT(A,i,j,LDA));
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
 int result = rmat_is_number(m, n, A, LDA);
 @endcode
 @see ris_number()
 @else
 @brief 全要素の数値判定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rmat_is_number(m, n, A, LDA);
 @endcode
 @see ris_number()
 @endif
 */
int rmat_is_number(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(!ris_number(MAT(A,i,j,LDA))){ return 0; }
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
 int result = rmat_has_nan(m, n, A, LDA);
 @endcode
 @see ris_nan()
 @else
 @brief NaN を検出。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rmat_has_nan(m, n, A, LDA);
 @endcode
 @see ris_nan()
 @endif
 */
int rmat_has_nan(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(ris_nan(MAT(A,i,j,LDA))){ return 1; }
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
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), rmat_get_s(), smat_print(), svec_free()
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
 rmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), rmat_get_s(), smat_print(), svec_free()
 @endif
 */
void rmat_print(int m, int n, rmulti **A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(m*n);
  rmat_get_s(m,n,s,m,A,LDA,format,digits);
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
 rmat_save(m, n, A, LDA, digits, "%s", "data.bin");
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
 rmat_save(m, n, A, LDA, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void rmat_save(int m, int n, rmulti **A, int LDA, int digits, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  char gmpfmt[16];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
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
 rmat_load(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see rset_s()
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
 rmat_load(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see rset_s()
 @endif
 */
void rmat_load(int m, int n, rmulti **A, int LDA, char* fmt, ...)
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
      rset_s(MAT(A,i,j,LDA),str);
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
 rmat_bin_save(m, n, A, LDA, "%s", "data.bin");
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
 rmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void rmat_bin_save(int m, int n, rmulti **A, int LDA, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with rmat_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 rmulti ** result = rmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、rmat_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 rmulti ** result = rmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
rmulti **rmat_bin_load(int *m, int *n, char* fmt, ...)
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
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rset_nan(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_nan().
 @code{.c}
 rmat_set_nan(m, n, A, LDA);
 @endcode
 @see rset_nan()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rset_nan(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_nan() に従う。
 @code{.c}
 rmat_set_nan(m, n, A, LDA);
 @endcode
 @see rset_nan()
 @endif
 */
void rmat_set_nan(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_nan(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_s().
 @code{.c}
 rmat_set_s(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_s()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_s() に従う。
 @code{.c}
 rmat_set_s(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_s()
 @endif
 */
void rmat_set_s(int m, int n, rmulti **B, int LDB, char **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_s(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rmat_set_d(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_d()
 @endif
 */
void rmat_set_d(int m, int n, rmulti **B, int LDB, const double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_d(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rmat_set_z(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_d()
 @endif
 */
void rmat_set_z(int m, int n, rmulti **B, int LDB, const dcomplex *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_d(MAT(B,i,j,LDB),Z_R(MAT(A,i,j,LDA)));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `rset_d(MAT(A,i,j,LDA),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `rset_d(MAT(A,i,j,LDA),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see rset_d()
 @endif
 */
void rmat_set_all_d(int m, int n, rmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_d(MAT(A,i,j,LDA),a);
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
 rmat_set_zeros(m, n, A, LDA);
 @endcode
 @see rmat_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_set_zeros(m, n, A, LDA);
 @endcode
 @see rmat_set_all_d()
 @endif
 */
void rmat_set_zeros(int m, int n, rmulti **A, int LDA)
{
  rmat_set_all_d(m,n,A,LDA,0);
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
 rmat_set_ones(m, n, A, LDA);
 @endcode
 @see rmat_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_set_ones(m, n, A, LDA);
 @endcode
 @see rmat_set_all_d()
 @endif
 */
void rmat_set_ones(int m, int n, rmulti **A, int LDA)
{
  rmat_set_all_d(m,n,A,LDA,1);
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
 rmat_set_eye(m, n, A, LDA);
 @endcode
 @see rset_d()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_set_eye(m, n, A, LDA);
 @endcode
 @see rset_d()
 @endif
 */
void rmat_set_eye(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rset_d(MAT(A,i,j,LDA),1); }
      else    { rset_d(MAT(A,i,j,LDA),0); }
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
 rmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see rset_rand(), rmul_rd(), radd_rd()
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
 rmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see rset_rand(), rmul_rd(), radd_rd()
 @endif
 */
void rmat_set_rand(int m, int n, rmulti **A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_rand(MAT(A,i,j,LDA));
      rmul_rd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),a);
      radd_rd(MAT(A,i,j,LDA),MAT(A,i,j,LDA),b);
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
 rmat_set_diag_r(m, n, A, LDA, a, offset);
 @endcode
 @see rset_r()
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
 rmat_set_diag_r(m, n, A, LDA, a, offset);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_set_diag_r(int m, int n, rmulti **A, int LDA, rmulti *a, int offset)
{
  int i,j;
  for(i=0; i<m; i++){
    j=i+offset;
    if(i>=0 && j>=0 && i<m && j<n){
      rset_r(MAT(A,i,j,LDA),a);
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
 rmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see rset_d()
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
 rmat_set_diag_d(m, n, A, LDA, a, offset);
 @endcode
 @see rset_d()
 @endif
 */
void rmat_set_diag_d(int m, int n, rmulti **A, int LDA, double a, int offset)
{
  int i,j;
  for(i=0; i<m; i++){
    j=i+offset;
    if(i>=0 && j>=0 && i<m && j<n){
      rset_d(MAT(A,i,j,LDA),a);
    }
  }
}




////////////////////////////////////////////////////////////////////////


/** @name rmulti型の行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=rget_d(MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 rmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=rget_d(MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 rmat_get_d(m, n, B, LDB, A, LDA);
 @endcode
 @see rget_d()
 @endif
 */
void rmat_get_d(int m, int n, double *B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=rget_d(MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_SET(MAT(B,i,j,LDB),rget_d(MAT(A,i,j,LDA)),0)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 rmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_SET(MAT(B,i,j,LDB),rget_d(MAT(A,i,j,LDA)),0)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 rmat_get_z(m, n, B, LDB, A, LDA);
 @endcode
 @see rget_d()
 @endif
 */
void rmat_get_z(int m, int n, dcomplex *B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SET(MAT(B,i,j,LDB),rget_d(MAT(A,i,j,LDA)),0);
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
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_cols_swap(m, n, A, LDA, k, l);
 @endcode
 @see rvec_swap()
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
 rmat_cols_swap(m, n, A, LDA, k, l);
 @endcode
 @see rvec_swap()
 @endif
 */
void rmat_cols_swap(int m, int n, rmulti **A, int LDA, int k, int l)
{
  if(k<n && l<n && k!=l){
    rvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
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
 rmat_cols_swap_index(m, n, A, LDA, I);
 @endcode
 @see rmat_allocate_prec(), rvec_swap(), rmat_swap(), rmat_free()
 @else
 @brief I に従って列を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_cols_swap_index(m, n, A, LDA, I);
 @endcode
 @see rmat_allocate_prec(), rvec_swap(), rmat_swap(), rmat_free()
 @endif
 */
void rmat_cols_swap_index(int m, int n, rmulti **A, int LDA, const int *I)
{
  int j,LDB;
  rmulti **B=NULL;
  LDB=m; B=rmat_allocate_prec(LDB,n,53);
  for(j=0; j<n; j++){ rvec_swap(m,&COL(B,j,LDB),&COL(A,I[j],LDA)); }
  rmat_swap(m,n,A,LDA,B,LDB);
  B=rmat_free(LDB,n,B);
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
 rmat_rows_swap(m, n, A, LDA, k, l);
 @endcode
 @see rswap()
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
 rmat_rows_swap(m, n, A, LDA, k, l);
 @endcode
 @see rswap()
 @endif
 */
void rmat_rows_swap(int m, int n, rmulti **A, int LDA, int k, int l)
{
  int j;
  if(k<m && l<m){
    for(j=0; j<n; j++){
      rswap(MAT(A,k,j,LDA),MAT(A,l,j,LDA));
    }
  }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型の行列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rmat_copy_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_copy_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= i < m, 0 <= j < n`, evaluate `rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rset_r(). A is m by n and B is n by m.
 @code{.c}
 rmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @else
 @brief 転置。`0 <= i < m, 0 <= j < n` の各添字で `rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rset_r() に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 rmat_transpose_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_transpose_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      rset_r(MAT(B,j,i,LDB),MAT(A,i,j,LDA));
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
 rmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see rvec_copy_rvec()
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
 rmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see rvec_copy_rvec()
 @endif
 */
void rmat_copy_col_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I)
{
  int j;
  for(j=0; j<n; j++){
    rvec_copy_rvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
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
 rmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see rset_r()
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
 rmat_copy_index(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_copy_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ rset_r(MAT(B,i,j,LDB),MAT(A,I[i],J[j],LDA)); }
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
 rmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see rset_r()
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
 rmat_index_copy(m, n, B, LDB, A, LDA, I, J);
 @endcode
 @see rset_r()
 @endif
 */
void rmat_index_copy(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(I!=NULL && J!=NULL){ rset_r(MAT(B,I[i],J[j],LDB),MAT(A,i,j,LDA)); }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= j < n, 0 <= i < m`, evaluate `rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rneg_r().
 @code{.c}
 rmat_neg_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rneg_r()
 @else
 @brief 符号反転。`0 <= j < n, 0 <= i < m` の各添字で `rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rneg_r() に従う。
 @code{.c}
 rmat_neg_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rneg_r()
 @endif
 */
void rmat_neg_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rneg_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= j < n, 0 <= i < m`, evaluate `rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rabs_r().
 @code{.c}
 rmat_abs_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs_r()
 @else
 @brief 絶対値。`0 <= j < n, 0 <= i < m` の各添字で `rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rabs_r() に従う。
 @code{.c}
 rmat_abs_rmat(m, n, B, LDB, A, LDA);
 @endcode
 @see rabs_r()
 @endif
 */
void rmat_abs_rmat(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA));
    }
  }
}


/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow radd_rr().
 @code{.c}
 rmat_add_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see radd_rr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは radd_rr() に従う。
 @code{.c}
 rmat_add_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see radd_rr()
 @endif
 */
void rmat_add_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow radd_rr().
 @code{.c}
 rmat_add_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see radd_rr()
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは radd_rr() に従う。
 @code{.c}
 rmat_add_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see radd_rr()
 @endif
 */
void rmat_add_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      radd_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rmat_sub_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rmat_sub_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rsub_rr()
 @endif
 */
void rmat_sub_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rmat_sub_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rmat_sub_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see rsub_rr()
 @endif
 */
void rmat_sub_rscalar_rmat(int m, int n, rmulti **C, int LDC, rmulti *a, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rsub_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rmat_sub_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rmat_sub_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rsub_rr()
 @endif
 */
void rmat_sub_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rsub_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rmul_rr().
 @code{.c}
 rmat_mul_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmul_rr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rmul_rr() に従う。
 @code{.c}
 rmat_mul_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmul_rr()
 @endif
 */
void rmat_mul_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rmul_rr().
 @code{.c}
 rmat_mul_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmul_rr()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rmul_rr() に従う。
 @code{.c}
 rmat_mul_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmul_rr()
 @endif
 */
void rmat_mul_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rmul_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= j < n, 0 <= i < m`, evaluate `rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rmul_rd().
 @code{.c}
 rmat_mul_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmul_rd()
 @else
 @brief 乗算。`0 <= j < n, 0 <= i < m` の各添字で `rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rmul_rd() に従う。
 @code{.c}
 rmat_mul_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmul_rd()
 @endif
 */
void rmat_mul_rmat_dscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rmul_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 rmat_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_zero(), radd_mul_rr(), rmat_copy_rmat()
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
 rmat_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_zero(), radd_mul_rr(), rmat_copy_rmat()
 @endif
 */
void rmat_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=rmat_allocate_prec(l,n,rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      rset_zero(MAT(Z,i,j,l)); // Z=0
      for(k=0; k<m; k++){
        radd_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z=A*B
      }
    }
  }
  rmat_copy_rmat(l,n,C,LDC,Z,l); // C=Z
  Z=rmat_free(l,n,Z);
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
 rmat_add_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_r(), radd_mul_rr(), rmat_copy_rmat()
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
 rmat_add_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_r(), radd_mul_rr(), rmat_copy_rmat()
 @endif
 */
void rmat_add_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=rmat_allocate_prec(l,n,rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      rset_r(MAT(Z,i,j,l),MAT(C,i,j,LDC)); // Z=C
      for(k=0; k<m; k++){
	radd_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB)); // Z+=A*B
      }
    }
  }
  rmat_copy_rmat(l,n,C,LDC,Z,l); // C=Z
  Z=rmat_free(l,n,Z);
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
 rmat_sub_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_r(), rsub_mul_rr(), rmat_copy_rmat()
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
 rmat_sub_mmul_rmat_rmat(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rset_r(), rsub_mul_rr(), rmat_copy_rmat()
 @endif
 */
void rmat_sub_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j,k;
  rmulti **Z=NULL;
  Z=rmat_allocate_prec(l,n,rmat_get_prec_max(l,n,C,LDC));
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      rset_r(MAT(Z,i,j,l),MAT(C,i,j,LDC));
      for(k=0; k<m; k++){
	rsub_mul_rr(MAT(Z,i,j,l),MAT(A,i,k,LDA),MAT(B,k,j,LDB));
      }
    }
  }
  rmat_copy_rmat(l,n,C,LDC,Z,l);
  Z=rmat_free(l,n,Z);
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
 rmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see rallocate_prec(), rmat_get_prec_max(), rmul_rr(), radd_rr(), rmfree()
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
 rmat_rank1op(m, n, B, LDB, A, LDA, a, x, y);
 @endcode
 @see rallocate_prec(), rmat_get_prec_max(), rmul_rr(), radd_rr(), rmfree()
 @endif
 */
void rmat_rank1op(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a, rmulti **x, rmulti **y)
{
  int i,j;
  rmulti *value=NULL;
  value=rallocate_prec(rmat_get_prec_max(m,n,B,LDB));
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rmul_rr(value,x[i],y[j]);                     // value=x[i]*y[j]
      rmul_rr(value,a,value);                       // value=a*x[i]*y[j]
      radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),value); // B(i,j)=A(i,j)+a*x[i]*y[j]
    }
  }
  value=rmfree(value);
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
 rmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see rset_r(), rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_diag_copy_rvec(m, n, A, LDA, a);
 @endcode
 @see rset_r(), rset_zero()
 @endif
 */
void rmat_diag_copy_rvec(int m, int n, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rset_r(MAT(A,i,j,LDA),a[i]); }
      else    { rset_zero(MAT(A,i,j,LDA)); }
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
 rmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see rset_r(), rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_diag_copy_r(m, n, A, LDA, a);
 @endcode
 @see rset_r(), rset_zero()
 @endif
 */
void rmat_diag_copy_r(int m, int n, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rset_r(MAT(A,i,j,LDA),a); }
      else    { rset_zero(MAT(A,i,j,LDA)); }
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
 rmat_diag_copy_d(m, n, A, LDA, a);
 @endcode
 @see rset_d(), rset_zero()
 @else
 @brief 対角要素を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_diag_copy_d(m, n, A, LDA, a);
 @endcode
 @see rset_d(), rset_zero()
 @endif
 */
void rmat_diag_copy_d(int m, int n, rmulti **A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rset_d(MAT(A,i,j,LDA),a); }
      else    { rset_zero(MAT(A,i,j,LDA)); }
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
 rmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see radd_rr(), rset_r()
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
 rmat_diag_add_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see radd_rr(), rset_r()
 @endif
 */
void rmat_diag_add_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 rmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see radd_rr(), rset_r()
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
 rmat_diag_add_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see radd_rr(), rset_r()
 @endif
 */
void rmat_diag_add_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ radd_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 rmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see rsub_rr(), rset_r()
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
 rmat_diag_sub_rvec(m, n, B, LDB, A, LDA, a);
 @endcode
 @see rsub_rr(), rset_r()
 @endif
 */
void rmat_diag_sub_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rsub_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a[i]); }
      else    { rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 rmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see rsub_rr(), rset_r()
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
 rmat_diag_sub_r(m, n, B, LDB, A, LDA, a);
 @endcode
 @see rsub_rr(), rset_r()
 @endif
 */
void rmat_diag_sub_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j){ rsub_rr(MAT(B,i,j,LDB),MAT(A,i,j,LDA),a); }
      else    { rset_r(MAT(B,i,j,LDB),MAT(A,i,j,LDA)); }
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
 rvec_sum_rmat(m, n, B, A, LDA);
 @endcode
 @see rsum_rvec()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_sum_rmat(m, n, B, A, LDA);
 @endcode
 @see rsum_rvec()
 @endif
 */
void rvec_sum_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ rsum_rvec(B[j],m,&COL(A,j,LDA)); }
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
 rvec_max_rmat(m, n, B, A, LDA);
 @endcode
 @see rmax_rvec()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_max_rmat(m, n, B, A, LDA);
 @endcode
 @see rmax_rvec()
 @endif
 */
void rvec_max_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ rmax_rvec(B[j],m,&COL(A,j,LDA)); }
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
 rvec_min_rmat(m, n, B, A, LDA);
 @endcode
 @see rmin_rvec()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_min_rmat(m, n, B, A, LDA);
 @endcode
 @see rmin_rvec()
 @endif
 */
void rvec_min_rmat(int m, int n, rmulti **B, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){ rmin_rvec(B[j],m,&COL(A,j,LDA)); }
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
 rmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_max_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmat_max_abs(rmulti *value, int m, int n, rmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs_r(value,MAT(A,0,0,LDA));  // value=abs(x[0])
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs_r(a,MAT(A,i,j,LDA));  // a=abs(x[i])
      if(gt_rr(a,value)){            // a>value
	rset_r(value,a);         // value=a
      }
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
 rmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_min_abs(value, m, n, A, LDA);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), lt_rr(), rset_r()
 @endif
 */
void rmat_min_abs(rmulti *value, int m, int n, rmulti **A, int LDA)
{
  int i,j;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs_r(value,MAT(A,0,0,LDA));  // value=abs(x[0])
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rabs_r(a,MAT(A,i,j,LDA));    // a=abs(x[i])
      if(lt_rr(a,value)){ // a<value
	rset_r(value,a); // value=a
      }
    }
  }
  a=rmfree(a);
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
 rmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see rmax_abs_sub_rvec_rvec()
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
 rmat_cols_max_abs_sub(x, m, n, A, LDA, B, LDB);
 @endcode
 @see rmax_abs_sub_rvec_rvec()
 @endif
 */
void rmat_cols_max_abs_sub(rmulti **x, int m, int n, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    rmax_abs_sub_rvec_rvec(x[j],m,&COL(A,j,LDA),&COL(B,j,LDB));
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
 rmat_cols_max_abs_sub_rvec(y, m, n, A, LDA, x);
 @endcode
 @see rmax_abs_sub_rvec_rvec()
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
 rmat_cols_max_abs_sub_rvec(y, m, n, A, LDA, x);
 @endcode
 @see rmax_abs_sub_rvec_rvec()
 @endif
 */
void rmat_cols_max_abs_sub_rvec(rmulti **y, int m, int n, rmulti **A, int LDA, rmulti **x)
{
  int j;
  for(j=0; j<n; j++){
    rmax_abs_sub_rvec_rvec(y[j],m,&COL(A,j,LDA),x);
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rmat_div_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rmat_div_rmat_rmat(m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rmat_div_rmat_rmat(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rmat_div_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rmat_div_rmat_rscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rmat_div_rmat_rscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rdiv_rr(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rmat_div_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rmat_div_rscalar_rmat(m, n, C, LDC, a, B, LDB);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rmat_div_rscalar_rmat(int m, int n, rmulti **C, int LDC, rmulti *a, rmulti **B, int LDB)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rdiv_rr(MAT(C,i,j,LDC),a,MAT(B,i,j,LDB));
    }
  }
}

/**
 @if en
 @brief Divide matrix entries by a double.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C Result storage for C.
 @param[in] LDC Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_div_d2(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmat_div_rmat_dscalar()
 @else
 @brief 行列要素を倍精度実数で除算。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C 結果 C の格納先。
 @param[in] LDC 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_div_d2(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rmat_div_rmat_dscalar()
 @endif
 */
void rmat_div_d2(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double b)
{
  rmat_div_rmat_dscalar(m,n,C,LDC,A,LDA,b);
}

/**
 @if en
 @brief Division. For `0 <= j < n, 0 <= i < m`, evaluate `rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow rdiv_rd().
 @code{.c}
 rmat_div_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rdiv_rd()
 @else
 @brief 除算。`0 <= j < n, 0 <= i < m` の各添字で `rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは rdiv_rd() に従う。
 @code{.c}
 rmat_div_rmat_dscalar(m, n, C, LDC, A, LDA, b);
 @endcode
 @see rdiv_rd()
 @endif
 */
void rmat_div_rmat_dscalar(int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rdiv_rd(MAT(C,i,j,LDC),MAT(A,i,j,LDA),b);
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
 rmat_inv_rmat(n, B, LDB, A, LDA);
 @endcode
 @see rmat_set_eye(), rsolve()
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
 rmat_inv_rmat(n, B, LDB, A, LDA);
 @endcode
 @see rmat_set_eye(), rsolve()
 @endif
 */
void rmat_inv_rmat(int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int info;
  rmat_set_eye(n,n,B,LDB);
  rsolve(n,n,B,LDB,A,LDA,&info);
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
 rmat_power(n, B, LDB, A, LDA, p);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_inv_rmat(), rmat_set_eye(), rmat_copy_rmat()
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
 rmat_power(n, B, LDB, A, LDA, p);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_inv_rmat(), rmat_set_eye(), rmat_copy_rmat()
 @endif
 */
void rmat_power(int n, rmulti **B, int LDB, rmulti **A, int LDA, int p)
{
  int LDZ,i;
  rmulti **Z=NULL;
  LDZ=n; Z=rmat_allocate_prec(LDZ,n,rmat_get_prec_max(n,n,B,LDB));
  if(p<0){
    rmat_inv_rmat(n,Z,LDZ,A,LDA);
    rmat_power(n,B,LDB,Z,LDZ,-p);
  }else if(p==0){
    rmat_set_eye(n,n,B,LDB);
  }else if(p==1){
    rmat_copy_rmat(n,n,B,LDB,A,LDA);
  }else{
    rmat_copy_rmat(n,n,B,LDB,A,LDA);
    for(i=1; i<p; i++){
      rmat_mmul_rmat_rmat(n,n,n,Z,LDZ,B,LDB,A,LDA);
      rmat_copy_rmat(n,n,B,LDB,Z,LDZ);
    }
  }
  Z=rmat_free(LDZ,n,Z);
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
 rmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see rvec_normalize_rvec()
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
 rmat_cols_normalize(m, n, B, LDB, A, LDA);
 @endcode
 @see rvec_normalize_rvec()
 @endif
 */
void rmat_cols_normalize(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    rvec_normalize_rvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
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
 rmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see rvec_normalize_sgn_rvec()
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
 rmat_cols_normalize_sgn(m, n, B, LDB, A, LDA);
 @endcode
 @see rvec_normalize_sgn_rvec()
 @endif
 */
void rmat_cols_normalize_sgn(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    rvec_normalize_sgn_rvec(m,&COL(B,j,LDB),&COL(A,j,LDA));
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
 @param[in] k Input k.
 @param[in] l Dimension l.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Compare entries in storage order (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`, `-1`, `+1`, `0`.
 @code{.c}
 int result = rmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see cmp_rr()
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
 int result = rmat_cmp(m, n, A, LDA, k, l, B, LDB);
 @endcode
 @see cmp_rr()
 @endif
 */
int rmat_cmp(int m, int n, rmulti **A, int LDA, int k, int l, rmulti **B, int LDB)
{
  int i,j,value;
  for(j=0; j<MIN2(n,l); j++){
    for(i=0; i<MIN2(m,k); i++){
      value=cmp_rr(MAT(A,i,j,LDA),MAT(B,i,j,LDB));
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
 @param[in] f Input f.
 @param[in] l Dimension l.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), rvec_func(), rset_nan()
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
 rmat_func_list2(m, n, A, LDA, f, l, x);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), rvec_func(), rset_nan()
 @endif
 */
void rmat_func_list2(int m, int n, rmulti **A, int LDA, func_t *f, int l, rmulti **x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(func_is_list(f) && i<func_asize(f) && func_is_list(func_aget(f,i)) && j<func_asize(func_aget(f,i))){
	rvec_func(MAT(A,i,j,LDA),func_aget(func_aget(f,i),j),l,x);
      }else{ rset_nan(MAT(A,i,j,LDA)); }
    }
  }
}

/** @} */



//EOF
