/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<strings.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_svec.h"
#include"is_ivec.h"

/**
 @if en
 @brief Allocate n string pointers and initialize each to NULL.
 @param[in] n Number of elements.
 @return Owned storage. Check for NULL and release with libis_svec_free().
 @details A zero-size allocation may return NULL. Invalid sizes or allocation failure for positive n invoke LIBIS_FAIL.
 @code{.c}
 char ** result = libis_svec_allocate(n);
 @endcode
 @see svec.c
 @else
 @brief 文字列ポインタを n 個確保し、それぞれを NULL で初期化する。
 @param[in] n 要素数。
 @return 呼出側所有。NULL を確認し、libis_svec_free() で解放する。
 @details n が 0 の場合は NULL を返すことがある。不正な寸法または n が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 char ** result = libis_svec_allocate(n);
 @endcode
 @see svec.c
 @endif
 */
char **libis_svec_allocate(int n)
{
  int i;
  char **x=NULL;
  x=libis_checked_storage(1,n,sizeof(char*));
  for(i=0; i<n; i++){ x[i]=NULL; }
  return x;
}

/**
 @if en
 @brief Release the allocation.
 @param[in] n Number of elements.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass NULL or the original vector with its original length. Release all owned strings, then the vector.
 @code{.c}
 char ** result = libis_svec_free(n, x);
 @endcode
 @see libis_char_del()
 @else
 @brief 確保した領域を解放。
 @param[in] n 要素数。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details NULL または確保時のベクトルとその長さを渡す。所有する文字列をすべて解放してからベクトルを解放する。
 @code{.c}
 char ** result = libis_svec_free(n, x);
 @endcode
 @see libis_char_del()
 @endif
 */
char **libis_svec_free(int n, char **x)
{
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){ x[i]=libis_char_del(x[i]); }
  free(x);
  x=NULL;
  return x;
}

// y=x
/**
 @if en
 @brief Copy entries from the source.
 @param[in] n Number of elements.
 @param[in,out] y Entries must be NULL or individually owned strings. Replaced strings are freed.
 @param[in] x Input x.
 @details Copy each string independently. Preserve NULL entries. Both vectors must be non-NULL.
 @code{.c}
 libis_svec_copy(n, y, x);
 @endcode
 @see libis_char_renew()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 要素数。
 @param[in,out] y 各要素は NULL または個別に所有する文字列。置換前の文字列は解放する。
 @param[in] x 入力 x。
 @details 各文字列を独立に複製する。NULL 要素は NULL のまま複製する。どちらのベクトルも NULL でないこと。
 @code{.c}
 libis_svec_copy(n, y, x);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_svec_copy(int n, char **y, char **x)
{
  int i;
  NULL_EXC2(y,x);
  for(i=0; i<n; i++){ y[i]=libis_char_renew(y[i],x[i],NULL); }
}

////////////////////////////////////////////////////////////////////////////////

// y=x
/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Number of elements.
 @param[in,out] y Entries must be NULL or individually owned strings. Replaced strings are freed.
 @param[in] x Input x.
 @details Convert each integer in x to its signed decimal string in y. Pass a non-NULL destination vector.
 @code{.c}
 libis_svec_set_ivec(n, y, x);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 要素数。
 @param[in,out] y 各要素は NULL または個別に所有する文字列。置換前の文字列は解放する。
 @param[in] x 入力 x。
 @details x の各整数を符号付きの 10 進文字列に変換して y に格納する。 出力ベクトル自体は NULL でないこと。
 @code{.c}
 libis_svec_set_ivec(n, y, x);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_svec_set_ivec(int n, char **y, int *x)
{
  int i;
  NULL_EXC1(y);
  for(i=0; i<n; i++){ y[i]=libis_char_renew_sprintf(y[i],NULL,"%d",x[i]); }
}

// y=ones(n,1)*x
/**
 @if en
 @brief Assign the same value throughout.
 @param[in] n Number of elements.
 @param[in,out] y Entries must be NULL or individually owned strings. Replaced strings are freed.
 @param[in] x Input x.
 @param[in] format A printf format accepting one double argument.
 @details Write an independent formatted copy of x to every entry. Formatting errors and results exceeding 10000 bytes invoke LIBIS_FAIL. Pass a non-NULL destination vector.
 @code{.c}
 libis_svec_set_all_d(n, y, x, format);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 同一の値で埋める。
 @param[in] n 要素数。
 @param[in,out] y 各要素は NULL または個別に所有する文字列。置換前の文字列は解放する。
 @param[in] x 入力 x。
 @param[in] format double 引数を 1 個取る printf 書式文字列。
 @details x を書式変換し、独立した文字列として各要素に格納する。変換エラーや 10000 バイトを超える結果では LIBIS_FAIL を呼ぶ。 出力ベクトル自体は NULL でないこと。
 @code{.c}
 libis_svec_set_all_d(n, y, x, format);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_svec_set_all_d(int n, char **y, double x, char *format)
{
  int i;
  NULL_EXC1(y);
  for(i=0; i<n; i++){ y[i]=libis_char_renew_sprintf(y[i],NULL,format,x); }
}

// y=ones(n,1)*x
/**
 @if en
 @brief Assign the same value throughout.
 @param[in] n Number of elements.
 @param[in,out] y Entries must be NULL or individually owned strings. Replaced strings are freed.
 @param[in] x Input x.
 @details Make independent copies of x. A NULL source clears all entries. Pass a non-NULL destination vector.
 @code{.c}
 libis_svec_set_all(n, y, x);
 @endcode
 @see libis_char_renew()
 @else
 @brief 同一の値で埋める。
 @param[in] n 要素数。
 @param[in,out] y 各要素は NULL または個別に所有する文字列。置換前の文字列は解放する。
 @param[in] x 入力 x。
 @details x を独立に複製する。x が NULL なら全要素を NULL にする。 出力ベクトル自体は NULL でないこと。
 @code{.c}
 libis_svec_set_all(n, y, x);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_svec_set_all(int n, char **y, char *x)
{
  int i;
  NULL_EXC1(y);
  char *value=libis_char_new(x,NULL);
  for(i=0; i<n; i++){ y[i]=libis_char_renew(y[i],value,NULL); }
  libis_char_del(value);
}

////////////////////////////////////////////////////////////////////////////////

// y=max(length(x))
/**
 @if en
 @brief Maximum string length.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @return Maximum byte count excluding the terminating NUL. NULL entries and empty ranges count as zero.
 @details Each byte count must fit in an int.
 @code{.c}
 int result = libis_svec_max_length(n, x);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @return 終端の NUL を除いた最大バイト数。NULL 要素および空の範囲は 0 とする。
 @details 各文字列のバイト数は int に収まること。
 @code{.c}
 int result = libis_svec_max_length(n, x);
 @endcode
 @see svec.c
 @endif
 */
int libis_svec_max_length(int n, char **x)
{
  int value=0,a,i;
  for(i=0; i<n; i++){
    if(x[i]==NULL){ a=0; }
    else          { a=(int)strlen(x[i]); }
    if(a>value){ value=a; }
  }
  return value;
}

// y=max(length(A(k,:))
/**
 @if en
 @brief Maximum string length.
 @param[in] n Number of columns.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Zero-based row index.
 @return Maximum byte count excluding the terminating NUL. NULL entries and empty ranges count as zero.
 @details Each byte count must fit in an int. Use column-major storage with stride LDA.
 @code{.c}
 int result = libis_smat_max_length_row(n, A, LDA, k);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] n 列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 0 始まりの行番号。
 @return 終端の NUL を除いた最大バイト数。NULL 要素および空の範囲は 0 とする。
 @details 各文字列のバイト数は int に収まること。 列間隔 LDA の列優先格納を使う。
 @code{.c}
 int result = libis_smat_max_length_row(n, A, LDA, k);
 @endcode
 @see svec.c
 @endif
 */
int libis_smat_max_length_row(int n, char **A, int LDA, int k)
{
  int value=0,a,j;
  for(j=0; j<n; j++){
    if(MAT(A,k,j,LDA)==NULL){ a=0; }
    else                    { a=(int)strlen(MAT(A,k,j,LDA)); }
    if(a>value){ value=a; }
  }
  return value;
}

// y=max(length(A(:,k))
/**
 @if en
 @brief Maximum string length.
 @param[in] m Number of rows.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Zero-based column index.
 @return Maximum byte count excluding the terminating NUL. NULL entries and empty ranges count as zero.
 @details Each byte count must fit in an int. Use column-major storage with stride LDA.
 @code{.c}
 int result = libis_smat_max_length_column(m, A, LDA, k);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] m 行数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 0 始まりの列番号。
 @return 終端の NUL を除いた最大バイト数。NULL 要素および空の範囲は 0 とする。
 @details 各文字列のバイト数は int に収まること。 列間隔 LDA の列優先格納を使う。
 @code{.c}
 int result = libis_smat_max_length_column(m, A, LDA, k);
 @endcode
 @see svec.c
 @endif
 */
int libis_smat_max_length_column(int m, char **A, int LDA, int k)
{
  int value=0,a,i;
  for(i=0; i<m; i++){
    if(MAT(A,i,k,LDA)==NULL){ a=0; }
    else                    { a=(int)strlen(MAT(A,i,k,LDA)); }
    if(a>value){ value=a; }
  }
  return value;
}

////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Check whether every string contains at least one character from match.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @param[in] match Set of bytes to look for.
 @return 1 if every entry matches, 0 otherwise. A NULL vector gives 0. A non-NULL vector of length zero gives 1.
 @details A NULL element or a NULL search set never matches.
 @code{.c}
 int result = libis_svec_all_have_any_char(n, x, match);
 @endcode
 @see libis_str_has_any_char()
 @else
 @brief すべての文字列が match のいずれかの文字を含むか判定。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @param[in] match 検索するバイトの集合。
 @return 全要素が一致条件を満たせば 1、それ以外は 0。ベクトル自体が NULL なら 0、NULL でなく長さが 0 なら 1。
 @details NULL の要素や NULL の検索集合は一致しない。
 @code{.c}
 int result = libis_svec_all_have_any_char(n, x, match);
 @endcode
 @see libis_str_has_any_char()
 @endif
 */
int libis_svec_all_have_any_char(int n, char **x, char *match)
{
  int i,ret=1;
  if(x==NULL){ return 0; }
  for(i=0; ret==1 && i<n; i++){
    if(!libis_str_has_any_char(x[i],match)){ ret=0; };
  }
  return ret;
}

////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Write entries.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @param[in] sep String between entries. NULL selects a single space.
 @details Write to stdout without a final newline. Print NULL entries as NULL.
 @code{.c}
 libis_svec_put(n, x, sep);
 @endcode
 @see svec.c
 @else
 @brief 要素を出力。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @param[in] sep 要素間の区切り文字列。NULL なら空白 1 個。
 @details 標準出力に末尾の改行なしで書き出す。NULL 要素は NULL と表示する。
 @code{.c}
 libis_svec_put(n, x, sep);
 @endcode
 @see svec.c
 @endif
 */
void libis_svec_put(int n, char **x, char *sep)
{
  int i;
  for(i=0; i<n; i++){
    if(i>0){ if(sep==NULL){ printf(" "); }else{ printf("%s",sep); } }
    if(x[i]==NULL){ printf("NULL"); }
    else          { printf("%s",x[i]); }
  }
}

/**
 @if en
 @brief Print formatted entries.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @param[in] name Optional label or NULL.
 @details Print one entry per line to stdout. A NULL input or element is printed as NULL. Pad on the left to the longest non-NULL string in the column, measured in bytes.
 @code{.c}
 libis_svec_print(n, x, name);
 @endcode
 @see libis_svec_max_length()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @details 要素ごとに 1 行ずつ標準出力に表示する。 入力全体または要素が NULL の場合は NULL と表示する。各列で NULL 以外の最長バイト数に合わせて左側に空白を補う。
 @code{.c}
 libis_svec_print(n, x, name);
 @endcode
 @see libis_svec_max_length()
 @endif
 */
void libis_svec_print(int n, char **x, const char *name)
{
  int i,l,k,a;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }  
  if(name!=NULL){ printf("%s=\n",name); }
  l=libis_svec_max_length(n,x);
  for(i=0; i<n; i++){
    a=x[i] ? (int)strlen(x[i]) : 4;
    for(k=0; k<l-a; k++){ printf(" "); }
    if(x[i]==NULL){ printf("NULL\n"); }
    else          { printf("%s\n",x[i]); }
  }
}

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] name Optional label or NULL.
 @details Print each row to stdout with space-separated columns. A NULL input or element is printed as NULL. Pad on the left to the longest non-NULL string in the column, measured in bytes.
 @code{.c}
 libis_smat_print(m, n, A, LDA, name);
 @endcode
 @see libis_ivec_allocate(), libis_smat_max_length_column(), libis_ivec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。省略時は NULL。
 @details 各行の列を空白で区切って標準出力に表示する。 入力全体または要素が NULL の場合は NULL と表示する。各列で NULL 以外の最長バイト数に合わせて左側に空白を補う。
 @code{.c}
 libis_smat_print(m, n, A, LDA, name);
 @endcode
 @see libis_ivec_allocate(), libis_smat_max_length_column(), libis_ivec_free()
 @endif
 */
void libis_smat_print(int m, int n, char **A, int LDA, const char *name)
{
  int i,j,a,k,*l=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s=\n",name); }
  l=libis_ivec_allocate(n);
  for(j=0; j<n; j++){ l[j]=libis_smat_max_length_column(m,A,LDA,j); }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(j>0){ printf(" "); }
      a=MAT(A,i,j,LDA) ? (int)strlen(MAT(A,i,j,LDA)) : 4;
      for(k=0; k<l[j]-a; k++){ printf(" "); }
      if(MAT(A,i,j,LDA)==NULL){ printf("NULL"); }
      else                    { printf("%s",MAT(A,i,j,LDA)); }
    }
    printf("\n");
  }
  l=libis_ivec_free(l);
}


//EOF
