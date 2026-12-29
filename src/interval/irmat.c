/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_svec.h"
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_irmulti.h"
#include"is_irvec.h"
#include"is_func.h"
#include"is_irsolve.h"
#include"is_irmat.h"

/**
 @file  irmat.c
 @brief 多倍長精度実数型rmultiの機械区間演算の行列に関する関数の定義.
 @details スカラーに関しては @ref irmulti.c を参照のこと.
          ベクトルに関しては @ref irvec.c を参照のこと.
          行列に関しては @ref irmat.c を参照のこと.
 */

/** @name irmulti型行列の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `irset_d(MAT(B0,i,j,LDB),MAT(B1,i,j,LDB),MAT(A,i,j,LDA),MAT(A,i,j,LDA))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B0 Writable result storage.
 @param[out] B1 Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irmat_set_d(m, n, B0, B1, LDB, A, LDA);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `irset_d(MAT(B0,i,j,LDB),MAT(B1,i,j,LDB),MAT(A,i,j,LDA),MAT(A,i,j,LDA))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irmat_set_d(m, n, B0, B1, LDB, A, LDA);
 @endcode
 @see irset_d()
 @endif
 */
void irmat_set_d(int m, int n, rmulti **B0, rmulti **B1, int LDB, const double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irset_d(MAT(B0,i,j,LDB),MAT(B1,i,j,LDB),MAT(A,i,j,LDA),MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `irset_r(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B0 Writable result storage.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irmat_copy_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see irset_r()
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `irset_r(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irmat_copy_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see irset_r()
 @endif
 */
void irmat_copy_irmat(int m, int n, rmulti **B0, int LDB0, rmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irset_r(MAT(B0,i,j,LDB0),MAT(B1,i,j,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/** @} */
/** @name irmulti型行列の入出力に関する関数 */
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
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irmat_print(m, n, A0, LDA0, A1, LDA1, name, format, digits);
 @endcode
 @see svec_allocate(), irmat_get_s(), smat_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmat_print(m, n, A0, LDA0, A1, LDA1, name, format, digits);
 @endcode
 @see svec_allocate(), irmat_get_s(), smat_print(), svec_free()
 @endif
 */
void irmat_print(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1, char *name, char format, int digits)
{
  char **s=NULL;
  if(A0==NULL || A1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(m*n);
  irmat_get_s(m,n,s,m,A0,LDA0,A1,LDA1,format,digits);
  smat_print(m,n,s,m,name);
  s=svec_free(m*n,s);
}

/** @} */
/** @name irmulti型行列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Format entries as strings.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 irmat_get_s(m, n, B, LDB, A0, LDA0, A1, LDA1, format, digits);
 @endcode
 @see char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 irmat_get_s(m, n, B, LDB, A0, LDA0, A1, LDA1, format, digits);
 @endcode
 @see char_renew()
 @endif
 */
void irmat_get_s(int m, int n, char **B, int LDB, rmulti **A0, int LDA0, rmulti **A1, int LDA1, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i,j;
  if(format=='e'){ LIBIS_FORMAT(f,"[%%+.%dR%c, %%+.%dR%c]",digits,format,digits,format); }
  else           { LIBIS_FORMAT(f,"[%%-.%dR%c, %%-.%dR%c]",digits,format,digits,format); }
  if(A0==NULL || A1==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      LIBIS_MPFR_FORMAT(buf,f,MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
      MAT(B,i,j,LDB)=char_renew(MAT(B,i,j,LDB),buf,NULL);
    }
  }
}

/** @} */
/** @name irmulti型行列に関する関数 */
/** @{ */

/**
 @if en
 @brief Transpose. For `0 <= j < n, 0 <= i < m`, evaluate `irset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B0 Writable result storage.
 @param[in] LDB0 Physical extent used in the offset below, in elements.
 @param[out] B1 Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irmat_transpose_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see irset_r()
 @else
 @brief 転置。`0 <= j < n, 0 <= i < m` の各添字で `irset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[in] LDB0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irmat_transpose_irmat(m, n, B0, LDB0, B1, LDB1, A0, LDA0, A1, LDA1);
 @endcode
 @see irset_r()
 @endif
 */
void irmat_transpose_irmat(int m, int n, rmulti **B0, int LDB0, rmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irset_r(MAT(B0,j,i,LDB0),MAT(B1,j,i,LDB1),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Midpoint. For `0 <= j < n, 0 <= i < m`, evaluate `irmid_r(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] LDmid Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 irmat_mid(m, n, mid, LDmid, A0, LDA0, A1, LDA1);
 @endcode
 @see irmid_r()
 @else
 @brief 中点。`0 <= j < n, 0 <= i < m` の各添字で `irmid_r(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] LDmid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 irmat_mid(m, n, mid, LDmid, A0, LDA0, A1, LDA1);
 @endcode
 @see irmid_r()
 @endif
 */
void irmat_mid(int m, int n, rmulti **mid, int LDmid, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irmid_r(MAT(mid,i,j,LDmid),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Radius. For `0 <= j < n, 0 <= i < m`, evaluate `irrad_r(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] rad Writable result storage.
 @param[in] LDrad Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irrad_r().
 @code{.c}
 irmat_rad(m, n, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see irrad_r()
 @else
 @brief 半径。`0 <= j < n, 0 <= i < m` の各添字で `irrad_r(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] LDrad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irrad_r() に従う。
 @code{.c}
 irmat_rad(m, n, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see irrad_r()
 @endif
 */
void irmat_rad(int m, int n, rmulti **rad, int LDrad, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irrad_r(MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= j < n, 0 <= i < m`, evaluate `irmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] LDmid Physical extent used in the offset below, in elements.
 @param[out] rad Writable result storage.
 @param[in] LDrad Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irmr().
 @code{.c}
 irmat_mr(m, n, mid, LDmid, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see irmr()
 @else
 @brief 中点と半径。`0 <= j < n, 0 <= i < m` の各添字で `irmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] LDmid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] LDrad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irmr() に従う。
 @code{.c}
 irmat_mr(m, n, mid, LDmid, rad, LDrad, A0, LDA0, A1, LDA1);
 @endcode
 @see irmr()
 @endif
 */
void irmat_mr(int m, int n, rmulti **mid, int LDmid, rmulti **rad, int LDrad, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irmr(MAT(mid,i,j,LDmid),MAT(rad,i,j,LDrad),MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1));
    }
  }
}

/**
 @if en
 @brief Compute interval centers and radii.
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Rounding: get_round_mode(), MPFR_RNDU. No return value.
 @code{.c}
 irmat_center_radius(m, n, Ac, LDAc, Ar, LDAr, A0, LDA0, A1, LDA1);
 @endcode
 @see get_round_mode(), set_round_mode(), rmat_sub_rmat_rmat(), rmat_mul_rmat_dscalar(), rmat_add_rmat_rmat()
 @else
 @brief 区間の中心と半径を計算。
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 丸めは get_round_mode(), MPFR_RNDU。 戻り値なし。
 @code{.c}
 irmat_center_radius(m, n, Ac, LDAc, Ar, LDAr, A0, LDA0, A1, LDA1);
 @endcode
 @see get_round_mode(), set_round_mode(), rmat_sub_rmat_rmat(), rmat_mul_rmat_dscalar(), rmat_add_rmat_rmat()
 @endif
 */
void irmat_center_radius(int m, int n, rmulti **Ac, int LDAc, rmulti **Ar, int LDAr, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  mpfr_rnd_t mode;
  mode=get_round_mode();
  set_round_mode(MPFR_RNDU);             // up
  rmat_sub_rmat_rmat(m,n,Ac,LDAc,A1,LDA1,A0,LDA0); // Ac=A1-A0
  rmat_mul_rmat_dscalar(m,n,Ac,LDAc,Ac,LDAc,0.5);   // Ac=(A1-A0)/2
  rmat_add_rmat_rmat(m,n,Ac,LDAc,Ac,LDAc,A0,LDA0); // Ac=(A1-A0)/2+A0
  rmat_sub_rmat_rmat(m,n,Ar,LDAr,Ac,LDAc,A0,LDA0); // Ar=Ac-A0
  set_round_mode(mode);                  // back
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
 irmat_set_nan(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see rmat_set_nan()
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
 irmat_set_nan(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see rmat_set_nan()
 @endif
 */
void irmat_set_nan(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  rmat_set_nan(m,n,A0,LDA0);
  rmat_set_nan(m,n,A1,LDA1);
}

/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `irset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A0 Writable result storage.
 @param[in] LDA0 Physical extent used in the offset below, in elements.
 @param[out] A1 Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irmat_set_all_d(m, n, A0, LDA0, A1, LDA1, a);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `irset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A0 書き込み可能な結果格納先。
 @param[in] LDA0 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] A1 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irmat_set_all_d(m, n, A0, LDA0, A1, LDA1, a);
 @endcode
 @see irset_d()
 @endif
 */
void irmat_set_all_d(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      irset_d(MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),a,a);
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
 irmat_set_zeros(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see irmat_set_all_d()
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
 irmat_set_zeros(m, n, A0, LDA0, A1, LDA1);
 @endcode
 @see irmat_set_all_d()
 @endif
 */
void irmat_set_zeros(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1)
{
  irmat_set_all_d(m,n,A0,LDA0,A1,LDA1,0);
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
 irmat_set_eye(m, n, A0, A1, LDA);
 @endcode
 @see rmat_set_eye()
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[out] A1 結果の上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmat_set_eye(m, n, A0, A1, LDA);
 @endcode
 @see rmat_set_eye()
 @endif
 */
void irmat_set_eye(int m, int n, rmulti **A0, rmulti **A1, int LDA)
{
  rmat_set_eye(m,n,A0,LDA);
  rmat_set_eye(m,n,A1,LDA);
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
 irmat_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), rvec_allocate_prec(), irset_d(), iradd_mul_rr_ws()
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
 irmat_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), rvec_allocate_prec(), irset_d(), iradd_mul_rr_ws()
 @endif
 */
void irmat_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k,rws_size;
  rmulti **Z0=NULL,**Z1=NULL,**rws=NULL;
  p0=rmat_get_prec_max(l,n,C0,LDC0); p1=rmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=rmat_allocate_prec(l,n,prec); Z1=rmat_allocate_prec(l,n,prec);
  rws_size=6; rws=rvec_allocate_prec(rws_size,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      irset_d(MAT(Z0,i,j,l),MAT(Z1,i,j,l),0,0);
      for(k=0; k<m; k++){
        iradd_mul_rr_ws(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1),rws_size,rws);
      }
    }
  }
  irmat_copy_irmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=rmat_free(l,n,Z0);
  Z1=rmat_free(l,n,Z1);
  rws=rvec_free(rws_size,rws);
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
 irmat_add_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irset_r(), iradd_mul_rr(), irmat_copy_irmat()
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
 irmat_add_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irset_r(), iradd_mul_rr(), irmat_copy_irmat()
 @endif
 */
void irmat_add_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  rmulti **Z0=NULL,**Z1=NULL;
  p0=rmat_get_prec_max(l,n,C0,LDC0); p1=rmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=rmat_allocate_prec(l,n,prec); Z1=rmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      irset_r(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(C0,i,j,LDC0),MAT(C1,i,j,LDC1));
      for(k=0; k<m; k++){
	iradd_mul_rr(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  irmat_copy_irmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=rmat_free(l,n,Z0); Z1=rmat_free(l,n,Z1);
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
 irmat_sub_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irset_r(), irsub_mul_rr(), irmat_copy_irmat()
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
 irmat_sub_mmul_irmat_irmat(l, m, n, C0, LDC0, C1, LDC1, A0, LDA0, A1, LDA1, B0, LDB0, B1, LDB1);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irset_r(), irsub_mul_rr(), irmat_copy_irmat()
 @endif
 */
void irmat_sub_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1)
{
  int p0,p1,prec,i,j,k;
  rmulti **Z0=NULL,**Z1=NULL;
  p0=rmat_get_prec_max(l,n,C0,LDC0); p1=rmat_get_prec_max(l,n,C1,LDC1); prec=MAX2(p0,p1);
  Z0=rmat_allocate_prec(l,n,prec); Z1=rmat_allocate_prec(l,n,prec);
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      irset_r(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(C0,i,j,LDC0),MAT(C1,i,j,LDC1));
      for(k=0; k<m; k++){
	irsub_mul_rr(MAT(Z0,i,j,l),MAT(Z1,i,j,l),MAT(A0,i,k,LDA0),MAT(A1,i,k,LDA1),MAT(B0,k,j,LDB0),MAT(B1,k,j,LDB1));
      }
    }
  }
  irmat_copy_irmat(l,n,C0,LDC0,C1,LDC1,Z0,l,Z1,l);
  Z0=rmat_free(l,n,Z0); Z1=rmat_free(l,n,Z1);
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
 @warning The solver status is not returned. Check nonsingularity before inversion.
 @code{.c}
 irmat_inv_irmat(n, B0, B1, LDB, A0, A1, LDA);
 @endcode
 @see irmat_set_eye(), irsolve()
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
 @warning 求解の状態値を返さないため逆行列の計算前に正則性を確認する。
 @code{.c}
 irmat_inv_irmat(n, B0, B1, LDB, A0, A1, LDA);
 @endcode
 @see irmat_set_eye(), irsolve()
 @endif
 */
void irmat_inv_irmat(int n, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA)
{
  int info;
  irmat_set_eye(n,n,B0,B1,LDB);
  irsolve(n,n,B0,B1,LDB,A0,A1,LDA,&info);
}

/**
 @if en
 @brief Sum the entries per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irvec_sum_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irsum_irvec()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irvec_sum_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irsum_irvec()
 @endif
 */
void irvec_sum_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ irsum_irvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Maximum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irvec_max_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmax_irvec()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irvec_max_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmax_irvec()
 @endif
 */
void irvec_max_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ irmax_irvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Upper maximum per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irvec_umax_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmax_up_irvec()
 @else
 @brief 列ごとの最大値の上限。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irvec_umax_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmax_up_irvec()
 @endif
 */
void irvec_umax_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ irmax_up_irvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Minimum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irvec_min_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmin_irvec()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irvec_min_irmat(m, n, B0, B1, A0, A1, LDA);
 @endcode
 @see irmin_irvec()
 @endif
 */
void irvec_min_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA)
{
  int j;
  for(j=0; j<n; j++){ irmin_irvec(B0[j],B1[j],m,&COL(A0,j,LDA),&COL(A1,j,LDA)); }
}

/**
 @if en
 @brief Evaluate a list of expressions in matrix form.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A0 Lower result bounds.
 @param[out] A1 Upper result bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] f Input f.
 @param[in] l Dimension l.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irmat_func_list2(m, n, A0, A1, LDA, f, l, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), irvec_func(), rset_nan()
 @else
 @brief 式リストを行列形式で評価。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A0 結果の下端。
 @param[out] A1 結果の上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] f 入力 f。
 @param[in] l 寸法 l。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmat_func_list2(m, n, A0, A1, LDA, f, l, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), func_aget(), irvec_func(), rset_nan()
 @endif
 */
void irmat_func_list2(int m, int n, rmulti **A0, rmulti **A1, int LDA, func_t *f, int l, rmulti **x0, rmulti **x1)
{
  int i,j;
  for(i=0; i<m; i++){      
    for(j=0; j<n; j++){
      if(func_is_list(f) && i<func_asize(f) && func_is_list(func_aget(f,i)) && j<func_asize(func_aget(f,i))){
	irvec_func(MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),func_aget(func_aget(f,i),j),l,x0,x1);
      }else{ rset_nan(MAT(A0,i,j,LDA)); rset_nan(MAT(A1,i,j,LDA)); }
    }
  }
}

/** @} */

//EOF
