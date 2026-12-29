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
 @brief Allocate element storage.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with svec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `x`.
 @code{.c}
 char ** result = svec_allocate(n);
 @endcode
 @see svec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、svec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `x`。
 @code{.c}
 char ** result = svec_allocate(n);
 @endcode
 @see svec.c
 @endif
 */
char **svec_allocate(int n)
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
 @param[in] n Dimension n.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `x`.
 @code{.c}
 char ** result = svec_free(n, x);
 @endcode
 @see char_del()
 @else
 @brief 確保した領域を解放。
 @param[in] n 寸法 n。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `x`。
 @code{.c}
 char ** result = svec_free(n, x);
 @endcode
 @see char_del()
 @endif
 */
char **svec_free(int n, char **x)
{
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){ x[i]=char_del(x[i]); }
  free(x);
  x=NULL;
  return x;
}

// y=x
/**
 @if en
 @brief Copy entries from the source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 svec_copy(n, y, x);
 @endcode
 @see char_new()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 svec_copy(n, y, x);
 @endcode
 @see char_new()
 @endif
 */
void svec_copy(int n, char **y, char **x)
{
  int i;
  NULL_EXC2(y,x);
  for(i=0; i<n; i++){ y[i]=char_new(x[i],NULL); }
}

////////////////////////////////////////////////////////////////////////////////

// y=x
/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 svec_set_si(n, y, x);
 @endcode
 @see char_renew_sprintf()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 svec_set_si(n, y, x);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void svec_set_si(int n, char **y, int *x)
{
  int i;
  NULL_EXC1(y);
  for(i=0; i<n; i++){ y[i]=char_renew_sprintf(y[i],NULL,"%d",x[i]); }
}

// y=ones(n,1)*x
/**
 @if en
 @brief Assign the same value throughout.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @param[in] format Input format.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 svec_set_all_d(n, y, x, format);
 @endcode
 @see char_renew_sprintf()
 @else
 @brief 同一の値で埋める。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @param[in] format 入力 format。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 svec_set_all_d(n, y, x, format);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void svec_set_all_d(int n, char **y, double x, char *format)
{
  int i;
  NULL_EXC1(y);
  for(i=0; i<n; i++){ y[i]=char_renew_sprintf(y[i],NULL,format,x); }
}

// y=ones(n,1)*x
/**
 @if en
 @brief Assign the same value throughout.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 svec_set_all(n, y, x);
 @endcode
 @see char_renew()
 @else
 @brief 同一の値で埋める。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 svec_set_all(n, y, x);
 @endcode
 @see char_renew()
 @endif
 */
void svec_set_all(int n, char **y, char *x)
{
  int i;
  NULL_EXC1(y);
  for(i=0; i<n; i++){ y[i]=char_renew(y[i],x,NULL); }
}

////////////////////////////////////////////////////////////////////////////////

// y=max(length(x))
/**
 @if en
 @brief Maximum string length.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Maximum string length (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = svec_max_length(n, x);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 文字列長の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = svec_max_length(n, x);
 @endcode
 @see svec.c
 @endif
 */
int svec_max_length(int n, char **x)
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
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @return Maximum string length (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = smat_max_length_row(n, A, LDA, k);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @return 文字列長の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = smat_max_length_row(n, A, LDA, k);
 @endcode
 @see svec.c
 @endif
 */
int smat_max_length_row(int n, char **A, int LDA, int k)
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
 @param[in] m Dimension m.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @return Maximum string length (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = smat_max_length_column(m, A, LDA, k);
 @endcode
 @see svec.c
 @else
 @brief 文字列長の最大値。
 @param[in] m 寸法 m。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @return 文字列長の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = smat_max_length_column(m, A, LDA, k);
 @endcode
 @see svec.c
 @endif
 */
int smat_max_length_column(int m, char **A, int LDA, int k)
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
 @brief Test membership.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] match Input match.
 @return Test membership (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `0`, `ret`.
 @code{.c}
 int result = svec_has(n, x, match);
 @endcode
 @see str_has_any_char()
 @else
 @brief 要素の有無を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] match 入力 match。
 @return 要素の有無を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `0`, `ret`。
 @code{.c}
 int result = svec_has(n, x, match);
 @endcode
 @see str_has_any_char()
 @endif
 */
int svec_has(int n, char **x, char *match)
{
  int i,ret=1;
  if(x==NULL){ return 0; }
  for(i=0; ret==1 && i<n; i++){
    if(!str_has_any_char(x[i],match)){ ret=0; };
  }
  return ret;
}

////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Write entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] sep Separator.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 svec_put(n, x, sep);
 @endcode
 @see svec.c
 @else
 @brief 要素を出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] sep 区切り文字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 svec_put(n, x, sep);
 @endcode
 @see svec.c
 @endif
 */
void svec_put(int n, char **x, char *sep)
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
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Display label.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 svec_print(n, x, name);
 @endcode
 @see svec_max_length()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 svec_print(n, x, name);
 @endcode
 @see svec_max_length()
 @endif
 */
void svec_print(int n, char **x, const char *name)
{
  int i,l,k,a;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }  
  if(name!=NULL){ printf("%s=\n",name); }
  l=svec_max_length(n,x);
  for(i=0; i<n; i++){
    a=(int)strlen(x[i]);
    for(k=0; k<l-a; k++){ printf(" "); }
    if(x[i]==NULL){ printf("NULL\n"); }
    else          { printf("%s\n",x[i]); }
  }
}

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
 smat_print(m, n, A, LDA, name);
 @endcode
 @see ivec_allocate(), smat_max_length_column(), ivec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 smat_print(m, n, A, LDA, name);
 @endcode
 @see ivec_allocate(), smat_max_length_column(), ivec_free()
 @endif
 */
void smat_print(int m, int n, char **A, int LDA, const char *name)
{
  int i,j,a,k,*l=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s=\n",name); }
  l=ivec_allocate(n);
  for(j=0; j<n; j++){ l[j]=smat_max_length_column(m,A,LDA,j); }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      if(j>0){ printf(" "); }
      a=(int)strlen(MAT(A,i,j,LDA));
      for(k=0; k<l[j]-a; k++){ printf(" "); }
      if(MAT(A,i,j,LDA)==NULL){ printf("NULL"); }
      else                    { printf("%s",MAT(A,i,j,LDA)); }
    }
    printf("\n");
  }
  l=ivec_free(l);
}


//EOF
