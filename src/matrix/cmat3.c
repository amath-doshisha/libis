/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dcomplex.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_rmat.h"
#include"is_rmat3.h"
#include"is_zmat.h"
#include"is_dmat.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_cmat3.h"
#include"is_func.h"

#include "libis_storage.h"

/**
 @file  cmat3.c
 @brief 多倍長精度複素数型cmultiの3次元配列に関する関数の定義
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////


/** @name icmulti型の3次元配列値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] LDA1 First storage dimension (row count including padding).
 @param[in] LDA2 Second storage dimension (column count including padding).
 @param[in] l Number of planes.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat3_free() using the same dimensions.
 @details Initialize all components to NaN at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see cmat3.c
 @else
 @brief 要素領域を確保。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat3_free() を呼んで解放する。
 @details 全成分を MPFR の既定精度の NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cmat3_allocate(LDA1, LDA2, l);
 @endcode
 @see cmat3.c
 @endif
 */
cmulti **libis_cmat3_allocate(int LDA1, int LDA2, int l)
{
  return libis_cvec_allocate(libis_count(libis_count(LDA1,LDA2),l));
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
 @return Owned storage. An empty allocation may return NULL. Release with libis_cmat3_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Entry (i,j,k) copies B at (I[i],J[j],K[k]). Supply valid source plane indices in K. The source plane count is not checked. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see libis_cvec_free()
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
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cmat3_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 要素 (i,j,k) には B の (I[i],J[j],K[k]) を複製する。入力の面数は検査しないため、K には有効な面の添字を指定する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cmat3_allocate_clone_index(LDA1, LDA2, l, B, LDB1, LDB2, I, J, K);
 @endcode
 @see libis_cvec_free()
 @endif
 */
cmulti **libis_cmat3_allocate_clone_index(int LDA1, int LDA2, int l, cmulti **B, int LDB1, int LDB2, int *I, int *J, int *K)
{
  int n=libis_count(libis_count(LDA1,LDA2),l);
  int plane=libis_count(LDB1,LDB2);
  if(!n) return libis_cvec_allocate(0);
  if(!plane || !I || !J || !K || !B) LIBIS_FAIL();
  cmulti **a=libis_checked_storage(1,n,sizeof *a);
  int used=0;
  for(int k=0;k<l;k++) for(int j=0;j<LDA2;j++) for(int i=0;i<LDA1;i++){
    if(I[i]<0 || I[i]>=LDB1 || J[j]<0 || J[j]>=LDB2 || K[k]<0) goto fail;
    int offset=J[j]*LDB1+I[i];
    if(K[k]>(INT_MAX-offset)/plane) goto fail;
    cmulti *value=B[K[k]*plane+offset];
    if(!value) goto fail;
    a[used]=libis_try_complex(0,value,NULL);
    if(!a[used]) goto fail;
    used++;
  }
  return a;
fail:
  libis_cvec_free(used,a);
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
 cmulti ** result = libis_cmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see libis_cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] LDA1 第 1 格納寸法（余白を含む行数）。
 @param[in] LDA2 第 2 格納寸法（余白を含む列数）。
 @param[in] l 面数。
 @param[in] A 確保した領域または NULL。寸法は確保時と同じ値を渡す。
 @return NULL。別名参照も無効になる。
 @details 全要素を解放してからポインタ配列を解放する。
 @code{.c}
 cmulti ** result = libis_cmat3_free(LDA1, LDA2, l, A);
 @endcode
 @see libis_cmfree()
 @endif
 */
cmulti **libis_cmat3_free(int LDA1, int LDA2, int l, cmulti **A)
{
  int i,j,k;
  if(A==NULL) return NULL;
  for(k=0; k<l; k++){
    for(j=0; j<LDA2; j++){
      for(i=0; i<LDA1; i++){
	MAT3(A,i,j,k,LDA1,LDA2)=libis_cmfree(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  free(A);
  return A=NULL;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cmat3_clone(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cmat3_clone(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cmat3_clone_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cmat3_clone_index(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cclone_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型の3次元配列のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(P,i,j,k,LDP1,LDP2)=libis_cget_prec(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] P Writable result storage.
 @param[in] LDP1 Physical extent used in the offset below, in elements.
 @param[in] LDP2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cget_prec().
 @code{.c}
 libis_cmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_cget_prec()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(P,i,j,k,LDP1,LDP2)=libis_cget_prec(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] P 書き込み可能な結果格納先。
 @param[in] LDP1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDP2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cget_prec() に従う。
 @code{.c}
 libis_cmat3_get_prec(m, n, l, P, LDP1, LDP2, A, LDA1, LDA2);
 @endcode
 @see libis_cget_prec()
 @endif
 */
void libis_cmat3_get_prec(int m, int n, int l, int *P, int LDP1, int LDP2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(P,i,j,k,LDP1,LDP2)=libis_cget_prec(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Maximum element precision, zero for an empty array.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] l Dimension l.
 @param[in] A Input A.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @return Maximum element precision in bits, or zero for empty input.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cget_prec()
 @else
 @brief 要素精度の最大値。空配列では零。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] l 寸法 l。
 @param[in] A 入力 A。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @return 最大の要素精度（ビット）。空の場合は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cmat3_get_prec_max(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cget_prec()
 @endif
 */
int libis_cmat3_get_prec_max(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int value,p,i=0,j=0,k=0;
  value=0;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	p=libis_cget_prec(MAT3(A,i,j,k,LDA1,LDA2));
	if(p>value){ value=p; }
      }
    }
  }
  return value;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の入出力に関する関数 */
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
 libis_cmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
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
 libis_cmat3_print(m, n, l, A, LDA1, LDA2, name, f, digits);
 @endcode
 @see mpfr_printf()
 @endif
 */
void libis_cmat3_print(int m, int n, int l, cmulti **A, int LDA1, int LDA2, const char *name, const char *f, int digits)
{
  int i,j,k,p;
  char format[128];
  const char *code=f ? f : "";
  if(code[0] && code[1] && strchr("UDNZYA",code[0])) code++;
  if(!code[0] || code[1] || !strchr("aAbBeEfFgG",code[0])) f="g";
  if(digits<0 || digits>INT_MAX-7) digits=6;
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){
    p=3;
    LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s  ",digits+p,digits,f,digits+p,digits,f);
  }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){
    p=7;
    LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s  ",digits+p,digits,f,digits+p,digits,f);
  }
  else{
    p=3;
    LIBIS_FORMAT(format,"(%%%d.%dR%s, %%%d.%dR%s) ",digits+p,digits,f,digits+p,digits,f);
  }
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s\n",name); }
  if(A==NULL || m<=0 || n<=0) return;
  for(k=0; k<l; k++){
    for(i=0; i<m; i++){
      for(j=0; j<n; j++){
	mpfr_printf(format,C_R(MAT3(A,i,j,k,LDA1,LDA2)),C_I(MAT3(A,i,j,k,LDA1,LDA2)));
      }
      printf("\n");
    }
  }
}


/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の値の設定に関する関数 */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cmat3_set_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cmat3_set_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cmat3_set_z(int m, int n, int l, cmulti **B, int LDB1, int LDB2, dcomplex *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_z(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cmat3_set_d(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat3_set_d(int m, int n, int l, cmulti **B, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_d(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_s().
 @code{.c}
 libis_cmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_s()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_s() に従う。
 @code{.c}
 libis_cmat3_set_s(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_s()
 @endif
 */
void libis_cmat3_set_s(int m, int n, int l, cmulti **B, int LDB1, int LDB2, char **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_s(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_z(MAT3(A,i,j,k,LDA1,LDA2),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cmat3_set_all_z(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_z(MAT3(A,i,j,k,LDA1,LDA2),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cmat3_set_all_z(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cmat3_set_all_z(int m, int n, int l, cmulti **A, int LDA1, int LDA2, dcomplex a)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_z(MAT3(A,i,j,k,LDA1,LDA2),a);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_dd().
 @code{.c}
 libis_cmat3_set_all_dd(m, n, l, A, LDA1, LDA2, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_dd() に従う。
 @code{.c}
 libis_cmat3_set_all_dd(m, n, l, A, LDA1, LDA2, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @endif
 */
void libis_cmat3_set_all_dd(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a_r, double a_i)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_dd(MAT3(A,i,j,k,LDA1,LDA2),a_r,a_i);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_d(MAT3(A,i,j,k,LDA1,LDA2),a)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_d(MAT3(A,i,j,k,LDA1,LDA2),a)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cmat3_set_all_d(m, n, l, A, LDA1, LDA2, a);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cmat3_set_all_d(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_d(MAT3(A,i,j,k,LDA1,LDA2),a);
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
 libis_cmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cmat3_set_all_d()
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
 libis_cmat3_set_zeros(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cmat3_set_all_d()
 @endif
 */
void libis_cmat3_set_zeros(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  libis_cmat3_set_all_d(m,n,l,A,LDA1,LDA2,0);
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
 libis_cmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cmat3_set_all_d()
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
 libis_cmat3_set_ones(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cmat3_set_all_d()
 @endif
 */
void libis_cmat3_set_ones(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  libis_cmat3_set_all_d(m,n,l,A,LDA1,LDA2,1);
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
 libis_cmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cd()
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
 libis_cmat3_set_rand(m, n, l, A, LDA1, LDA2, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cd()
 @endif
 */
void libis_cmat3_set_rand(int m, int n, int l, cmulti **A, int LDA1, int LDA2, double a, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_rand(MAT3(A,i,j,k,LDA1,LDA2));
	libis_cmul_cd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),a);
	libis_cadd_cd(MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_nan().
 @code{.c}
 libis_cmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cset_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_nan() に従う。
 @code{.c}
 libis_cmat3_set_nan(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cset_nan()
 @endif
 */
void libis_cmat3_set_nan(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_inf().
 @code{.c}
 libis_cmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cset_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_inf() に従う。
 @code{.c}
 libis_cmat3_set_inf(m, n, l, A, LDA1, LDA2);
 @endcode
 @see libis_cset_inf()
 @endif
 */
void libis_cmat3_set_inf(int m, int n, int l, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_inf(MAT3(A,i,j,k,LDA1,LDA2),1,1);
      }
    }
  }
}



////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_cget_z(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cget_z().
 @code{.c}
 libis_cmat3_get_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cget_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_cget_z(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cget_z() に従う。
 @code{.c}
 libis_cmat3_get_z(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cget_z()
 @endif
 */
void libis_cmat3_get_z(int m, int n, int l, dcomplex *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_cget_z(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の要素の配置に関する関数 */
/** @{ */

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の自動精度調整モードが機能する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_c()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cmat3_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat3_copy(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_r().
 @code{.c}
 libis_cmat3_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。
 @code{.c}
 libis_cmat3_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cmat3_copy_rmat3(int m, int n, int l, cmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_r(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_rr().
 @code{.c}
 libis_cmat3_copy_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_rr() に従う。
 @code{.c}
 libis_cmat3_copy_rmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cset_rr()
 @endif
 */
void libis_cmat3_copy_rmat3_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_rr().
 @code{.c}
 libis_cmat3_copy_r_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_rr() に従う。
 @code{.c}
 libis_cmat3_copy_r_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cset_rr()
 @endif
 */
void libis_cmat3_copy_r_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_rr().
 @code{.c}
 libis_cmat3_copy_rmat3_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cset_rr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_rr() に従う。
 @code{.c}
 libis_cmat3_copy_rmat3_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cset_rr()
 @endif
 */
void libis_cmat3_copy_rmat3_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_rr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}
//ここまで

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_c()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cmat3_copy_index(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat3_copy_index(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,I[i],J[j],K[k],LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cmat3_index_copy(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cmat3_index_copy(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_c(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cset_r().
 @code{.c}
 libis_cmat3_index_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_r()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。
 @code{.c}
 libis_cmat3_index_copy_rmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2, I, J, K);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cmat3_index_copy_rmat3(int m, int n, int l, cmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cset_r(MAT3(B,I[i],J[j],K[k],LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}


/**
 @if en
 @brief Real part. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)))`.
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
 libis_rmat3_real_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @else
 @brief 実部。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)))` を実行する。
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
 libis_rmat3_real_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat3_real_cmat3(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_R(MAT3(A,i,j,k,LDA1,LDA2)));
      }
    }
  }
}

/**
 @if en
 @brief Imaginary part. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)))`.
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
 libis_rmat3_imag_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @else
 @brief 虚部。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)))` を実行する。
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
 libis_rmat3_imag_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rmat3_imag_cmat3(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rset_r(MAT3(B,i,j,k,LDB1,LDB2),C_I(MAT3(A,i,j,k,LDA1,LDA2)));
      }
    }
  }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cconj_c().
 @code{.c}
 libis_cmat3_conj(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cconj_c()
 @else
 @brief 複素共役。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cconj_c() に従う。
 @code{.c}
 libis_cmat3_conj(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cconj_c()
 @endif
 */
void libis_cmat3_conj(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cconj_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cneg_c().
 @code{.c}
 libis_cmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cneg_c()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cneg_c() に従う。
 @code{.c}
 libis_cmat3_neg(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cneg_c()
 @endif
 */
void libis_cmat3_neg(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cneg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cmat3_add(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cmat3_add(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cmat3_add_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cmat3_add_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cmat3_add_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cmat3_add_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cmat3_add_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cadd_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cmat3_add_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cmat3_add_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cmat3_add_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cmat3_add_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cmat3_add_rmat3_cscalar(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        libis_cadd_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat3_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat3_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cmat3_sub_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cmat3_sub_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cmat3_sub_rmat3_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cmat3_sub_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cmat3_sub_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cmat3_sub_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat3_sub_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat3_sub_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cmat3_sub_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cmat3_sub_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cmat3_sub_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cmat3_sub_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cmat3_sub_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cmat3_sub_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cmat3_sub_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cmat3_sub_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cmat3_sub_cscalar_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cmat3_sub_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cmat3_sub_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cmat3_sub_rmat3_cscalar(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_csub_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cmat3_mul(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cmat3_mul(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cmat3_mul_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cmat3_mul_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cmat3_mul_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cmat3_mul_c(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cmat3_mul_c(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cmul_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cmat3_mul_r(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cmat3_mul_r(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cmat3_mul_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cmat3_mul_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cmat3_mul_rmat3_cscalar(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cmul_cr(MAT3(C,i,j,k,LDC1,LDC2),b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/** @} */

///////////////////////////////////

/** @name cmulti型の3次元配列の数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rabs_c().
 @code{.c}
 libis_rmat3_abs_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rabs_c()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rabs_c() に従う。
 @code{.c}
 libis_rmat3_abs_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_rabs_c()
 @endif
 */
void libis_rmat3_abs_cmat3(int m, int n, int l, rmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rabs_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cabsc_c().
 @code{.c}
 libis_cmat3_absc(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_cabsc_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cabsc_c() に従う。
 @code{.c}
 libis_cmat3_absc(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2);
 @endcode
 @see libis_cabsc_c()
 @endif
 */
void libis_cmat3_absc(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cabsc_c(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//ここまで

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_rarg_c().
 @code{.c}
 libis_rmat3_arg_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rarg_c()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_rarg_c() に従う。
 @code{.c}
 libis_rmat3_arg_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_rarg_c()
 @endif
 */
void libis_rmat3_arg_cmat3(int m, int n, int l, rmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_rarg_c(MAT3(B,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

//追加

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
 libis_cmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_sum_cmat()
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
 libis_cmat3_sum(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_sum_cmat()
 @endif
 */
void libis_cmat3_sum(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_cvec_sum_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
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
 libis_cmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_max_cmat()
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
 libis_cmat3_max(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_max_cmat()
 @endif
 */
void libis_cmat3_max(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_cvec_max_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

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
 libis_cmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_min_cmat()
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
 libis_cmat3_min(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cvec_min_cmat()
 @endif
 */
void libis_cmat3_min(int m, int n, int l, cmulti **B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_cvec_min_cmat(m,n,&MAT3(B,0,0,k,LDB1,LDB2),&MAT3(A,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat3_div(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat3_div(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cmat3_div_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cmat3_div_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cmat3_div_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cmat3_div_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cmat3_div_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cmat3_div_rmat3_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat3_div_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat3_div_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cmat3_div_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cmat3_div_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cmat3_div_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cmat3_div_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cmat3_div_rmat3_cscalar(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cmat3_div_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cmat3_div_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cmat3_div_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cmat3_div_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cmat3_div_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cmat3_div_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cmat3_div_cscalar_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cdiv_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cmat3_pow(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cmat3_pow(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cmat3_pow_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cmat3_pow_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cmat3_pow_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cmat3_pow_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cmat3_pow_rmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cmat3_pow_rmat3_cmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cmat3_pow_c2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cmat3_pow_c2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cmat3_pow_r2(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cmat3_pow_r2(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cmat3_pow_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cmat3_pow_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cmat3_pow_rmat3_cscalar(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cmat3_pow_c1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cmat3_pow_c1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cmat3_pow_r1(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cmat3_pow_r1(int m, int n, int l, cmulti **C, int LDC1, int LDC2, rmulti *a, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_rc(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cmat3_pow_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cmat3_pow_cscalar_rmat3(m, n, l, C, LDC1, LDC2, a, B, LDB1, LDB2);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cmat3_pow_cscalar_rmat3(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti *a, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cpow_cr(MAT3(C,i,j,k,LDC1,LDC2),a,MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

//追加

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cexp10_floor_log10_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in,out] A The scalar routine overwrites both components of each element.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cexp10_floor_log10_abs_sub_cd().
 @code{.c}
 libis_cmat3_exp10_floor_log10_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cexp10_floor_log10_abs_sub_cd()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cexp10_floor_log10_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in,out] A 各要素の実部と虚部は下位関数の作業領域として更新される。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cexp10_floor_log10_abs_sub_cd() に従う。
 @code{.c}
 libis_cmat3_exp10_floor_log10_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cexp10_floor_log10_abs_sub_cd()
 @endif
 */
void libis_cmat3_exp10_floor_log10_abs_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cexp10_floor_log10_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_cexp2_floor_log2_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in,out] A The scalar routine overwrites both components of each element.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cexp2_floor_log2_abs_sub_cd().
 @code{.c}
 libis_cmat3_exp2_floor_log2_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cexp2_floor_log2_abs_sub_cd()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_cexp2_floor_log2_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in,out] A 各要素の実部と虚部は下位関数の作業領域として更新される。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cexp2_floor_log2_abs_sub_cd() に従う。
 @code{.c}
 libis_cmat3_exp2_floor_log2_abs_sub(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_cexp2_floor_log2_abs_sub_cd()
 @endif
 */
void libis_cmat3_exp2_floor_log2_abs_sub(int m, int n, int l, cmulti **C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, double b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_cexp2_floor_log2_abs_sub_cd(MAT3(C,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
}

//ここまで
/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型の3次元配列の要素の比較に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_nan(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cis_nan().
 @code{.c}
 libis_isnan_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_nan()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_nan(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cis_nan() に従う。
 @code{.c}
 libis_isnan_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_nan()
 @endif
 */
void libis_isnan_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_nan(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_inf(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cis_inf().
 @code{.c}
 libis_isinf_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_inf()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_inf(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cis_inf() に従う。
 @code{.c}
 libis_isinf_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_inf()
 @endif
 */
void libis_isinf_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_inf(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_number(MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B Integer flags, nonzero for true and zero for false.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_cis_number().
 @code{.c}
 libis_isnumber_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_number()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_number(MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_cis_number() に従う。
 @code{.c}
 libis_isnumber_cmat3(m, n, l, B, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_cis_number()
 @endif
 */
void libis_isnumber_cmat3(int m, int n, int l, int *B, int LDB1, int LDB2, cmulti **A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(B,i,j,k,LDB1,LDB2)=libis_cis_number(MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_cc()
 @endif
 */
void libis_eq_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_eq_cr()
 @endif
 */
void libis_eq_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cc()
 @endif
 */
void libis_eq_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cr()
 @endif
 */
void libis_eq_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_eq_cr()
 @endif
 */
void libis_eq_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_eq_cr(b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_cc()
 @endif
 */
void libis_ne_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ne_cr()
 @endif
 */
void libis_ne_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cc()
 @endif
 */
void libis_ne_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cr()
 @endif
 */
void libis_ne_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ne_cr()
 @endif
 */
void libis_ne_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ne_cr(b,MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_cc()
 @endif
 */
void libis_ge_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_ge_cr()
 @endif
 */
void libis_ge_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_cc()
 @endif
 */
void libis_ge_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_cr()
 @endif
 */
void libis_ge_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_ge_rc()
 @endif
 */
void libis_ge_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_ge_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_cc()
 @endif
 */
void libis_gt_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_gt_cr()
 @endif
 */
void libis_gt_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_cc()
 @endif
 */
void libis_gt_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_cr()
 @endif
 */
void libis_gt_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_gt_rc()
 @endif
 */
void libis_gt_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_gt_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_cc()
 @endif
 */
void libis_le_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_le_cr()
 @endif
 */
void libis_le_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_cc()
 @endif
 */
void libis_le_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_cr()
 @endif
 */
void libis_le_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_le_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_le_rc()
 @endif
 */
void libis_le_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_le_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cmat3_cmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_cc()
 @endif
 */
void libis_lt_cmat3_cmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cmat3_rmat3(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_lt_cr()
 @endif
 */
void libis_lt_cmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_cc()
 @endif
 */
void libis_lt_cmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cmat3_rscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_cr()
 @endif
 */
void libis_lt_cmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, cmulti **A, int LDA1, int LDA2, rmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_cr(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/**
 @if en
 @brief Comparison mask. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). libis_lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 比較と NaN の扱いは libis_lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rmat3_cscalar(m, n, l, C, LDC1, LDC2, A, LDA1, LDA2, b);
 @endcode
 @see libis_lt_rc()
 @endif
 */
void libis_lt_rmat3_cscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, cmulti *b)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	MAT3(C,i,j,k,LDC1,LDC2)=libis_lt_rc(MAT3(A,i,j,k,LDA1,LDA2),b);
      }
    }
  }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name cmulti型の写像に関する関数 */
/** @{ */

/** @} */

//EOF
