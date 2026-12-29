/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_strings.h"
#include"is_svec.h"
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_icvec.h"
#include"is_icmat.h"
#include"is_func.h"
#include"is_icsolve.h"

#include "libis_storage.h"
#include <string.h>

/**
 @file icmat.c
 @if en
 @brief Matrix operations for multiple-precision complex intervals.
 @see @ref icmulti.c, @ref icvec.c
 @else
 @brief 多倍長精度の複素区間を用いた行列演算。
 @see @ref icmulti.c, @ref icvec.c
 @endif
 */

/** @name icmulti型行列の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icset_c(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icset_c().
 @code{.c}
 libis_icmat_copy_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_c()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `libis_icset_c(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[out] B0 出力区間の下端。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icset_c() に従う。
 @code{.c}
 libis_icmat_copy_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_c()
 @endif
 */
void libis_icmat_copy_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icset_c(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Enclose real entries with outward rounding and zero imaginary parts.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_copy_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_r()
 @else
 @brief 実数成分は外向きに丸めて包含し、虚数成分を零とする。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_copy_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_r()
 @endif
 */
void libis_icmat_copy_irmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  for(int j=0;j<n;j++){
    for(int i=0;i<m;i++){
      libis_icset_r(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Enclose real entries with outward rounding and zero imaginary parts.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] A0 Input A0.
 @param[in] LDA0 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_copy_rmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0);
 @endcode
 @see libis_icset_r()
 @else
 @brief 実数成分は外向きに丸めて包含し、虚数成分を零とする。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] A0 入力 A0。
 @param[in] LDA0 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_copy_rmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0);
 @endcode
 @see libis_icset_r()
 @endif
 */
void libis_icmat_copy_rmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0)
{
  for(int j=0;j<n;j++){
    for(int i=0;i<m;i++){
      libis_icset_r(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A0,i,j,LDA0));
    }
  }
}

/** @} */
/** @name icmulti型行列の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] name Display label.
 @param[in] format One of a, A, e, E, f, F, g or G. Other codes select g.
 @param[in] digits Precision for formatting. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_print(m, n, A0, LDA0, A1, LDA1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_icmat_get_s(), libis_smat_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format a、A、e、E、f、F、g、G のいずれか。その他は g。
 @param[in] digits 書式の精度。負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_print(m, n, A0, LDA0, A1, LDA1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_icmat_get_s(), libis_smat_print(), libis_svec_free()
 @endif
 */
void libis_icmat_print(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1, char *name, char format, int digits)
{
  char **s=NULL;
  if(A0==NULL || A1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(libis_count(m,n));
  libis_icmat_get_s(m,n,s,m,A0,LDA0,A1,LDA1,format,digits);
  libis_smat_print(m,n,s,m,name);
  s=libis_svec_free(libis_count(m,n),s);
}

/** @} */
/** @name icmulti型行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Format lower bounds downward and upper bounds upward.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] format One of a, A, e, E, f, F, g or G. Other codes select g.
 @param[in] digits Precision for formatting. Negative values select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_icmat_get_s(m, n, B, LDB, A0, LDA0, A1, LDA1, format, digits);
 @endcode
 @see libis_char_renew()
 @else
 @brief 下端を下向き、上端を上向きに丸めて文字列化する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] format a、A、e、E、f、F、g、G のいずれか。その他は g。
 @param[in] digits 書式の精度。負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_icmat_get_s(m, n, B, LDB, A0, LDA0, A1, LDA1, format, digits);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_icmat_get_s(int m, int n, char **B, int LDB, cmulti **A0, int LDA0, cmulti **A1, int LDA1, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  if(!format || !strchr("aAeEfFgG",format)) format='g';
  if(digits<0) digits=6;
  if(format=='e'){ LIBIS_FORMAT(f,"[%%+.%dRD%c%%+.%dRD%ci, %%+.%dRU%c%%+.%dRU%ci]",digits,format,digits,format,digits,format,digits,format); }
  else           { LIBIS_FORMAT(f,"[%%-.%dRD%c%%+.%dRD%ci, %%-.%dRU%c%%+.%dRU%ci]",digits,format,digits,format,digits,format,digits,format); }
  if(A0==NULL || A1==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,C_R(MAT(A0,i,j,LDA0)),C_I(MAT(A0,i,j,LDA0)),C_R(MAT(A1,i,j,LDA1)),C_I(MAT(A1,i,j,LDA1)));
      MAT(B,i,j,LDB)=libis_char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}

/** @} */
/** @name icmulti型行列に関する関数 */
/** @{ */

/**
 @if en
 @brief Transpose. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icset_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of input columns (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Store n rows and m columns in each output. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icset_c().
 @code{.c}
 libis_icmat_transpose_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_c()
 @else
 @brief 転置。`0 <= j < n, 0 <= i < m` の各添字で `libis_icset_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 入力の列数（非負）。
 @param[out] B0 出力区間の下端。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 各出力は n 行 m 列。MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icset_c() に従う。
 @code{.c}
 libis_icmat_transpose_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_c()
 @endif
 */
void libis_icmat_transpose_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icset_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Transpose. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of input columns (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Store n rows and m columns in each output. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icset_r().
 @code{.c}
 libis_icmat_transpose_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_r()
 @else
 @brief 転置。`0 <= j < n, 0 <= i < m` の各添字で `libis_icset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 入力の列数（非負）。
 @param[out] B0 出力区間の下端。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 各出力は n 行 m 列。MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icset_r() に従う。
 @code{.c}
 libis_icmat_transpose_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icset_r()
 @endif
 */
void libis_icmat_transpose_irmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Conjugate transpose. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icconj_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of input columns (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Store n rows and m columns in each output. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icconj_c().
 @code{.c}
 libis_icmat_ctranspose_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icconj_c()
 @else
 @brief 共役転置。`0 <= j < n, 0 <= i < m` の各添字で `libis_icconj_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 入力の列数（非負）。
 @param[out] B0 出力区間の下端。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 各出力は n 行 m 列。MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icconj_c() に従う。
 @code{.c}
 libis_icmat_ctranspose_icmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icconj_c()
 @endif
 */
void libis_icmat_ctranspose_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icconj_c(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Midpoint. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icmid_c(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[out] mid Midpoints.
 @param[in] LDmid Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icmid_c().
 @code{.c}
 libis_cmat_mid_icmat(m, n, mid, LDmid, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmid_c()
 @else
 @brief 中点。`0 <= j < n, 0 <= i < m` の各添字で `libis_icmid_c(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] LDmid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icmid_c() に従う。
 @code{.c}
 libis_cmat_mid_icmat(m, n, mid, LDmid, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmid_c()
 @endif
 */
void libis_cmat_mid_icmat(int m, int n, cmulti **mid, int LDmid, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icmid_c(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Radius. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icrad_c(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[out] rad Radii.
 @param[in] LDrad Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icrad_c().
 @code{.c}
 libis_cmat_rad_icmat(m, n, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icrad_c()
 @else
 @brief 半径。`0 <= j < n, 0 <= i < m` の各添字で `libis_icrad_c(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[out] rad 各区間の半径。
 @param[in] LDrad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icrad_c() に従う。
 @code{.c}
 libis_cmat_rad_icmat(m, n, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icrad_c()
 @endif
 */
void libis_cmat_rad_icmat(int m, int n, cmulti **rad, int LDrad, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icrad_c(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= j < n, 0 <= i < m`, evaluate `libis_icmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[out] mid Midpoints.
 @param[in] LDmid Physical extent used in the offset below, in elements.
 @param[out] rad Radii.
 @param[in] LDrad Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icmr().
 @code{.c}
 libis_icmat_mr(m, n, mid, LDmid, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmr()
 @else
 @brief 中点と半径。`0 <= j < n, 0 <= i < m` の各添字で `libis_icmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] LDmid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] rad 各区間の半径。
 @param[in] LDrad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icmr() に従う。
 @code{.c}
 libis_icmat_mr(m, n, mid, LDmid, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmr()
 @endif
 */
void libis_icmat_mr(int m, int n, cmulti **mid, int LDmid, cmulti **rad, int LDrad, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Compute a midpoint and a covering radius for each component of each entry.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] Ac Result storage for Ac.
 @param[in] LDAc Leading dimension in elements.
 @param[out] Ar Result storage for Ar.
 @param[in] LDAr Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Round upward without changing the default rounding mode. No return value.
 @code{.c}
 libis_icmat_center_radius(m, n, Ac, LDAc, Ar, LDAr, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmr()
 @else
 @brief 各要素の成分ごとに中点と両端を覆う半径を求める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] Ac 結果 Ac の格納先。
 @param[in] LDAc 格納寸法（要素単位）。
 @param[out] Ar 結果 Ar の格納先。
 @param[in] LDAr 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 既定の丸めモードを変更せず上向きに丸める。 戻り値なし。
 @code{.c}
 libis_icmat_center_radius(m, n, Ac, LDAc, Ar, LDAr, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmr()
 @endif
 */
void libis_icmat_center_radius(int m, int n, cmulti **Ac, int LDAc, cmulti **Ar, int LDAr, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  for(int j=0;j<n;j++){
    for(int i=0;i<m;i++){
      libis_icmr(MAT(Ac,i,j,LDAc),MAT(Ar,i,j,LDAr),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Fill with NaN.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A0 Lower result bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[out] A1 Upper result bounds.
 @param[in] LDA1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_set_nan(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_cmat_set_nan()
 @else
 @brief NaN で埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[out] A1 結果の上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_set_nan(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_cmat_set_nan()
 @endif
 */
void libis_icmat_set_nan(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  libis_cmat_set_nan(m,n,A0,LDA0);
  libis_cmat_set_nan(m,n,A1,LDA1);
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `libis_icset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a)`.
 @param[in] m Number of rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[out] A0 Lower endpoints of the output intervals.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[out] A1 Upper endpoints of the output intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] a Value of every point interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow libis_icset_d().
 @code{.c}
 libis_icmat_set_all_d(m, n, A0, LDA0, A1, LDA1, a);
 @endcode
 @see libis_icset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `libis_icset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a)` を実行する。
 @param[in] m 行数（非負）。
 @param[in] n 列数（非負）。
 @param[out] A0 出力区間の下端。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] A1 出力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全要素に設定する一点区間の値。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは libis_icset_d() に従う。
 @code{.c}
 libis_icmat_set_all_d(m, n, A0, LDA0, A1, LDA1, a);
 @endcode
 @see libis_icset_d()
 @endif
 */
void libis_icmat_set_all_d(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_icset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a);
    }
  }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A0 Lower result bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[out] A1 Upper result bounds.
 @param[in] LDA1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_set_zeros(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmat_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[out] A1 結果の上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_set_zeros(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see libis_icmat_set_all_d()
 @endif
 */
void libis_icmat_set_zeros(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1)
{
  libis_icmat_set_all_d(m,n,A0,LDA0,A1,LDA1,0);
}

/**
 @if en
 @brief Set the identity pattern.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A0 Lower result bounds.
 @param[out] A1 Upper result bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_set_eye(m, n, A0, A1, LDA);
 @endcode
 @see libis_cmat_set_eye()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[out] A1 結果の上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_set_eye(m, n, A0, A1, LDA);
 @endcode
 @see libis_cmat_set_eye()
 @endif
 */
void libis_icmat_set_eye(int m, int n, cmulti **A0, cmulti **A1, int LDA)
{
  libis_cmat_set_eye(m,n,A0,LDA);
  libis_cmat_set_eye(m,n,A1,LDA);
}

/**
 @if en
 @brief Matrix product C = A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C0 Lower result bounds.
 @param[in] LDC0 Leading dimension in elements.
 @param[out] C1 Upper result bounds.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[in] B1 Upper bounds.
 @param[in] LDB1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_icmat_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_cc(), libis_icmat_copy_icmat()
 @else
 @brief 行列積 C = A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C0 結果の下端。
 @param[in] LDC0 格納寸法（要素単位）。
 @param[out] C1 結果の上端。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[in] B1 上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_icmat_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_cc(), libis_icmat_copy_icmat()
 @endif
 */
void libis_icmat_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  cmulti **Z0=NULL,**Z1=NULL;
  p0=libis_cmat_get_prec_max(l,n,C0,LDC0); p1=libis_cmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=libis_cmat_allocate_prec(l,n,prec); Z1=libis_cmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_icset_d(MAT(Z0,i,j,l),MAT(Z1,i,j,l),0,0);
      for(k=0; k<m; k++){
        libis_icadd_mul_cc(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  libis_icmat_copy_icmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=libis_cmat_free(l,n,Z0);
  Z1=libis_cmat_free(l,n,Z1);
}

/**
 @if en
 @brief Matrix product C = A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C0 Lower result bounds.
 @param[in] LDC0 Leading dimension in elements.
 @param[out] C1 Upper result bounds.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[in] B1 Upper bounds.
 @param[in] LDB1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_icmat_mmul_irmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_rc(), libis_icmat_copy_icmat()
 @else
 @brief 行列積 C = A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C0 結果の下端。
 @param[in] LDC0 格納寸法（要素単位）。
 @param[out] C1 結果の上端。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[in] B1 上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_icmat_mmul_irmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_rc(), libis_icmat_copy_icmat()
 @endif
 */
void libis_icmat_mmul_irmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  cmulti **Z0=NULL,**Z1=NULL;
  p0=libis_cmat_get_prec_max(l,n,C0,LDC0); p1=libis_cmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=libis_cmat_allocate_prec(l,n,prec); Z1=libis_cmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_icset_d(MAT(Z0,i,j,l),MAT(Z1,i,j,l),0,0);
      for(k=0; k<m; k++){
        libis_icadd_mul_rc(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  libis_icmat_copy_icmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=libis_cmat_free(l,n,Z0);
  Z1=libis_cmat_free(l,n,Z1);
}

/**
 @if en
 @brief Matrix product C = A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C0 Lower result bounds.
 @param[in] LDC0 Leading dimension in elements.
 @param[out] C1 Upper result bounds.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[in] B1 Upper bounds.
 @param[in] LDB1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_icmat_mmul_icmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_cr(), libis_icmat_copy_icmat()
 @else
 @brief 行列積 C = A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C0 結果の下端。
 @param[in] LDC0 格納寸法（要素単位）。
 @param[out] C1 結果の上端。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[in] B1 上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_icmat_mmul_icmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_d(), libis_icadd_mul_cr(), libis_icmat_copy_icmat()
 @endif
 */
void libis_icmat_mmul_icmat_irmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  cmulti **Z0=NULL,**Z1=NULL;
  p0=libis_cmat_get_prec_max(l,n,C0,LDC0); p1=libis_cmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=libis_cmat_allocate_prec(l,n,prec); Z1=libis_cmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_icset_d(MAT(Z0,i,j,l),MAT(Z1,i,j,l),0,0);
      for(k=0; k<m; k++){
        libis_icadd_mul_cr(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  libis_icmat_copy_icmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=libis_cmat_free(l,n,Z0);
  Z1=libis_cmat_free(l,n,Z1);
}

/**
 @if en
 @brief Accumulate C = C + A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] C0 Initial data and updated result.
 @param[in] LDC0 Leading dimension in elements.
 @param[in,out] C1 Initial data and updated result.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[in] B1 Upper bounds.
 @param[in] LDB1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_icmat_add_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_c(), libis_icadd_mul_cc(), libis_icmat_copy_icmat()
 @else
 @brief 積を加算 C = C + A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] C0 初期値と更新後の値。
 @param[in] LDC0 格納寸法（要素単位）。
 @param[in,out] C1 初期値と更新後の値。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[in] B1 上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_icmat_add_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_c(), libis_icadd_mul_cc(), libis_icmat_copy_icmat()
 @endif
 */
void libis_icmat_add_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  cmulti **Z0=NULL,**Z1=NULL;
  p0=libis_cmat_get_prec_max(l,n,C0,LDC0); p1=libis_cmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=libis_cmat_allocate_prec(l,n,prec); Z1=libis_cmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_icset_c(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(C0,i,j,LDC0),MAT(C1,i,j,LDC1));
      for(k=0; k<m; k++){
	libis_icadd_mul_cc(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  libis_icmat_copy_icmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=libis_cmat_free(l,n,Z0); Z1=libis_cmat_free(l,n,Z1);
}

/**
 @if en
 @brief Subtract C = C − A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] C0 Initial data and updated result.
 @param[in] LDC0 Leading dimension in elements.
 @param[in,out] C1 Initial data and updated result.
 @param[in] LDC1 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] LDB0 Leading dimension in elements.
 @param[in] B1 Upper bounds.
 @param[in] LDB1 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 libis_icmat_sub_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_c(), libis_icsub_mul_cc(), libis_icmat_copy_icmat()
 @else
 @brief 積を減算 C = C − A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] C0 初期値と更新後の値。
 @param[in] LDC0 格納寸法（要素単位）。
 @param[in,out] C1 初期値と更新後の値。
 @param[in] LDC1 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] LDB0 格納寸法（要素単位）。
 @param[in] B1 上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 libis_icmat_sub_mmul_icmat_icmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_icset_c(), libis_icsub_mul_cc(), libis_icmat_copy_icmat()
 @endif
 */
void libis_icmat_sub_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  cmulti **Z0=NULL,**Z1=NULL;
  p0=libis_cmat_get_prec_max(l,n,C0,LDC0); p1=libis_cmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=libis_cmat_allocate_prec(l,n,prec); Z1=libis_cmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      libis_icset_c(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(C0,i,j,LDC0),MAT(C1,i,j,LDC1));
      for(k=0; k<m; k++){
	libis_icsub_mul_cc(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  libis_icmat_copy_icmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=libis_cmat_free(l,n,Z0); Z1=libis_cmat_free(l,n,Z1);
}

/**
 @if en
 @brief Invert a square matrix by solving A B = I.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] LDB Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning If the solver reports failure, all output entries are set to NaN.
 @code{.c}
 libis_icmat_inv_icmat(n, B0, B1, LDB, A0, A1, LDA);
 @endcode
 @see libis_icmat_set_eye(), libis_icsolve()
 @else
 @brief A B = I を解いて逆行列を計算。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 求解が失敗を報告した場合は結果の全要素を NaN にする。
 @code{.c}
 libis_icmat_inv_icmat(n, B0, B1, LDB, A0, A1, LDA);
 @endcode
 @see libis_icmat_set_eye(), libis_icsolve()
 @endif
 */
void libis_icmat_inv_icmat(int n, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA)
{
  int info;
  if(n<=0) return;
  libis_icmat_set_eye(n,n,B0,B1,LDB);
  libis_icsolve(n,n,B0,B1,LDB,A0,A1,LDA,&info);
  if(info!=0) libis_icmat_set_nan(n,n,B0,LDB,B1,LDB);
}

/**
 @if en
 @brief Sum each column.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_sum_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icsum_icvec()
 @else
 @brief 各列の和を求める。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icvec_sum_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icsum_icvec()
 @endif
 */
void libis_icvec_sum_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_icsum_icvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Select the first interval with the largest computed midpoint in each column.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_max_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmax_icvec()
 @else
 @brief 各列で計算した中点が最大の最初の区間を選ぶ。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icvec_max_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmax_icvec()
 @endif
 */
void libis_icvec_max_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_icmax_icvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Select the first interval with the largest upper endpoint in each column.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_umax_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmax_up_icvec()
 @else
 @brief 各列で上端が最大の最初の区間を選ぶ。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icvec_umax_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmax_up_icvec()
 @endif
 */
void libis_icvec_umax_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_icmax_up_icvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Select the first interval with the smallest computed midpoint in each column.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_min_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmin_icvec()
 @else
 @brief 各列で計算した中点が最小の最初の区間を選ぶ。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icvec_min_icmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see libis_icmin_icvec()
 @endif
 */
void libis_icvec_min_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ libis_icmin_icvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Evaluate a list of rows. Missing entries and entries in non-list rows produce NaN.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A0 Lower result bounds.
 @param[out] A1 Upper result bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] f Input f.
 @param[in] l Number of input intervals.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icmat_func_list2(m, n, A0, A1, LDA, f, l, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_icvec_func(), libis_cset_nan()
 @else
 @brief 行ごとのリストを評価する。欠けた要素とリストでない行の各要素は NaN とする。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[out] A1 結果の上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] f 入力 f。
 @param[in] l 入力区間の個数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmat_func_list2(m, n, A0, A1, LDA, f, l, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_aget(), libis_icvec_func(), libis_cset_nan()
 @endif
 */
void libis_icmat_func_list2(int m, int n, cmulti **A0, cmulti **A1, int LDA, func_t *f, int l, cmulti **x0, cmulti **x1)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(libis_func_is_list(f) && i<libis_func_asize(f) && libis_func_is_list(f->a[i]) && j<libis_func_asize(libis_func_aget(f,i))){
	libis_icvec_func(MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),libis_func_aget(libis_func_aget(f,i),j),l,x0,x1);
      }else{ libis_cset_nan(MAT(A0,i,j,LDA)); libis_cset_nan(MAT(A1,i,j,LDA)); }
    }
  }
}

/** @} */

//EOF
