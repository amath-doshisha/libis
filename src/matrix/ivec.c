/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_ivec.h"
#include"is_svec.h"
#include"mt19937ar.h"

/**
 @if en
 @brief Scale entries by a.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_scale(n, x, a);
 @endcode
 @see ivec.c
 @else
 @brief 各要素を a 倍。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_scale(n, x, a);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_scale(int n, int *x, int a)
{
  int i;
  for(i=0; i<n; i++) x[i]*=a;
}

// X!=Y
/**
 @if en
 @brief Test any difference.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] Y Input Y.
 @return Test any difference (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `0`, `1`.
 @code{.c}
 int result = ivec_ne(n, X, Y);
 @endcode
 @see ivec.c
 @else
 @brief 少なくとも一つ異なるか判定。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] Y 入力 Y。
 @return 少なくとも一つ異なるか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = ivec_ne(n, X, Y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_ne(int n, int *X, int *Y)
{
  int i;
  if(n<=0) return 0;
  for(i=0; i<n; i++){
    if(X[i]!=Y[i]) return 1;
  }
  return 0;
}

// X==Y
/**
 @if en
 @brief Test every pair for `==`.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] Y Input Y.
 @return Test every pair for `==` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `0`, `1`.
 @code{.c}
 int result = ivec_eq(n, X, Y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] Y 入力 Y。
 @return 全要素対で `==` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = ivec_eq(n, X, Y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_eq(int n, int *X, int *Y)
{
  int i;
  if(n<=0){ return 0; }
  for(i=0; i<n; i++){
    if(X[i]!=Y[i]){ return 0; }
  }
  return 1;
}

// X<=>Y
/**
 @if en
 @brief Compare entries in storage order.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] m Dimension m.
 @param[in] Y Input Y.
 @return Compare entries in storage order (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `-1`, `+1`, `0`.
 @code{.c}
 int result = ivec_cmp(n, X, m, Y);
 @endcode
 @see ivec.c
 @else
 @brief 格納順に要素を比較。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] m 寸法 m。
 @param[in] Y 入力 Y。
 @return 格納順に要素を比較（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `-1`, `+1`, `0`。
 @code{.c}
 int result = ivec_cmp(n, X, m, Y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_cmp(int n, int *X, int m, int *Y)
{
  int i;
  for(i=0; i<MIN2(n,m); i++){
    if     (X[i]<Y[i]){ return -1; } // X<Y
    else if(X[i]>Y[i]){ return +1; } // X>Y
  }
  if     (n<m){ return -1; } // X<Y
  else if(n>m){ return +1; } // X>Y
  else        { return  0; } // X=Y
}

// x[i]>y for all i
/**
 @if en
 @brief Test every pair for `>`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `>` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_all_gt(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_all_gt(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_all_gt(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]<=y){ value=0; } }
  return value;
}

// x[i]>=y for all i
/**
 @if en
 @brief Test every pair for `>=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `>=` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_all_ge(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_all_ge(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_all_ge(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]<y){ value=0; } }
  return value;
}

// x[i]<y for all i
/**
 @if en
 @brief Test every pair for `<`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `<` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_all_lt(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_all_lt(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_all_lt(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]>=y){ value=0; } }
  return value;
}

// x[i]<=y for all i
/**
 @if en
 @brief Test every pair for `<=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `<=` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_all_le(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_all_le(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_all_le(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]>y){ value=0; } }
  return value;
}

/**
 @if en
 @brief First index equal to value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @return Zero-based index or −1 if absent.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `i`, `-1`.
 @code{.c}
 int result = ivec_first_index_if(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と等しい最初の添字。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return 0 始まりの添字。なければ −1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `i`, `-1`。
 @code{.c}
 int result = ivec_first_index_if(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_first_index_if(int n, int *X, int value)
{
  int i;
  for(i=0; i<n; i++){
    if(X[i]==value) return i;
  }
  return -1;
}

/**
 @if en
 @brief First index differing from value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @return Zero-based index or −1 if absent.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `i`, `-1`.
 @code{.c}
 int result = ivec_first_index_if_not(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と異なる最初の添字。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return 0 始まりの添字。なければ −1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `i`, `-1`。
 @code{.c}
 int result = ivec_first_index_if_not(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_first_index_if_not(int n, int *X, int value)
{
  int i;
  for(i=0; i<n; i++){
    if(X[i]!=value) return i;
  }
  return -1;
}

/**
 @if en
 @brief Collect indices with X[i] == value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @param[out] pm Number of matching indices.
 @return Owned storage. Check for NULL and release with ivec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `I`.
 @code{.c}
 int* result = ivec_allocate_index_if(n, X, value, pm);
 @endcode
 @see ivec_count_if(), ivec_allocate()
 @else
 @brief X[i] が value と等しい添字を列挙。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @param[out] pm 該当する添字の個数。
 @return 呼出側所有。NULL を確認し、ivec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `I`。
 @code{.c}
 int* result = ivec_allocate_index_if(n, X, value, pm);
 @endcode
 @see ivec_count_if(), ivec_allocate()
 @endif
 */
int* ivec_allocate_index_if(int n, int *X, int value, int *pm)
{
  int i,j,m,*I=NULL;
  m=ivec_count_if(n,X,value); (*pm)=m;
  if(m<=0){ I=NULL; }
  else{
    I=ivec_allocate(m);
    for(i=0,j=0; i<n; i++){
      if(X[i]==value) I[j++]=i;
    }
  }
  return I;
}

/**
 @if en
 @brief Collect indices with X[i] != value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @param[out] pm Number of matching indices.
 @return Owned storage. Check for NULL and release with ivec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `I`.
 @code{.c}
 int* result = ivec_allocate_index_if_not(n, X, value, pm);
 @endcode
 @see ivec_count_if_not(), ivec_allocate()
 @else
 @brief X[i] が value と異なる添字を列挙。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @param[out] pm 該当する添字の個数。
 @return 呼出側所有。NULL を確認し、ivec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `I`。
 @code{.c}
 int* result = ivec_allocate_index_if_not(n, X, value, pm);
 @endcode
 @see ivec_count_if_not(), ivec_allocate()
 @endif
 */
int* ivec_allocate_index_if_not(int n, int *X, int value, int *pm)
{
  int i,j,m,*I=NULL;
  m=ivec_count_if_not(n,X,value); (*pm)=m;
  if(m<=0){ I=NULL; }
  else{
    I=ivec_allocate(m);
    for(i=0,j=0; i<n; i++){
      if(X[i]!=value) I[j++]=i;
    }
  }
  return I;
}

/**
 @if en
 @brief Count entries equal to value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @return Count entries equal to value (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `count`.
 @code{.c}
 int result = ivec_count_if(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と等しい要素数。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return value と等しい要素数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `count`。
 @code{.c}
 int result = ivec_count_if(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_count_if(int n, int *X, int value)
{
  int i,count=0;
  for(i=0; i<n; i++){
    if(X[i]==value) count++;
  }
  return count;
}

/**
 @if en
 @brief Count entries differing from value.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] value Input value.
 @return Count entries differing from value (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `count`.
 @code{.c}
 int result = ivec_count_if_not(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と異なる要素数。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return value と異なる要素数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `count`。
 @code{.c}
 int result = ivec_count_if_not(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_count_if_not(int n, int *X, int value)
{
  int i,count=0;
  for(i=0; i<n; i++){
    if(X[i]!=value) count++;
  }
  return count;
}

//////////////////////////////////////////////////////////////////////////////////////////

// max(X)
/**
 @if en
 @brief Maximum entry.
 @param[in] n Positive element count.
 @param[in] X Input X.
 @return Maximum entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_max(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] X 入力 X。
 @return 最大要素（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_max(n, X);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_max(int n, int *X)
{
  int value,i;
  value=X[0];
  for(i=1; i<n; i++){
    if(X[i]>value) value=X[i];
  }
  return value;
}

// min(X)
/**
 @if en
 @brief Minimum entry.
 @param[in] n Positive element count.
 @param[in] X Input X.
 @return Minimum entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_min(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] X 入力 X。
 @return 最小要素（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_min(n, X);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_min(int n, int *X)
{
  int value,i;
  value=X[0];
  for(i=1; i<n; i++){
    if(X[i]<value) value=X[i];
  }
  return value;
}

//////////////////////////////////////////////////////////////////////////////////////////

// sum(x)
/**
 @if en
 @brief Sum the entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum the entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `value`.
 @code{.c}
 int result = ivec_sum(n, x);
 @endcode
 @see ivec.c
 @else
 @brief 要素の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `value`。
 @code{.c}
 int result = ivec_sum(n, x);
 @endcode
 @see ivec.c
 @endif
 */
int ivec_sum(int n, int *x)
{
  int value=0,i;
  for(i=0; i<n; i++) value+=x[i];
  return value;
}

// sum(x)/n
/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, sum divided by n (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = ivec_average(n, x);
 @endcode
 @see ivec_sum()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = ivec_average(n, x);
 @endcode
 @see ivec_sum()
 @endif
 */
double ivec_average(int n, int *x)
{
  double value;
  value=ivec_sum(n,x);
  value/=n;
  return value;
}


//////////////////////////////////////////////////////////////////////////////////////////

// sort X as X[0] <= X[1] <= X[2] <= ... <= X[n-1]
// if I==NULL, then I is not ussed.
// if I!=NULL, then I is stored with sorted indexes
/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_sort(n, X, I);
 @endcode
 @see ivec_set_grid(), ivec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_sort(n, X, I);
 @endcode
 @see ivec_set_grid(), ivec_quick_sort()
 @endif
 */
void ivec_sort(int n, int *X, int *I)
{
  if(I!=NULL){ ivec_set_grid(n,I); }
  ivec_quick_sort(n,X,I,0,n-1);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_quick_sort(n, X, I, left, right);
 @endcode
 @see ivec_swap_at()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_quick_sort(n, X, I, left, right);
 @endcode
 @see ivec_swap_at()
 @endif
 */
void ivec_quick_sort(int n, int *X, int *I, int left, int right)
{
  int i,last;
  if(left>=right) return;
  ivec_swap_at(X,left,(left+right)/2);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(X[i]<X[left]){
      ++last;
      ivec_swap_at(X,last,i);
      if(I!=NULL) ivec_swap_at(I,last,i);      
    }
  }
  ivec_swap_at(X,left,last);
  if(I!=NULL) ivec_swap_at(I,left,last);
  ivec_quick_sort(n,X,I,left,last-1);
  ivec_quick_sort(n,X,I,last+1,right);
}

//////////////////////////////////////////////////////////////////////////////////////////

// store the list of indexes, x is not destroyed
/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_sort_index(I, n, X);
 @endcode
 @see ivec_allocate(), ivec_copy(), ivec_sort(), ivec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_sort_index(I, n, X);
 @endcode
 @see ivec_allocate(), ivec_copy(), ivec_sort(), ivec_free()
 @endif
 */
void ivec_sort_index(int *I, int n, int *X)
{
  int *Y=NULL;
  Y=ivec_allocate(n);
  ivec_copy(n,Y,X);
  ivec_sort(n,Y,I);
  Y=ivec_free(Y);
}

//////////////////////////////////////////////////////////////////////////////////////////

// X[i] <=> X[j]
/**
 @if en
 @brief Exchange entries at two indices.
 @param[in,out] X Initial data and updated result.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_swap_at(X, i, j);
 @endcode
 @see ivec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] X 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_swap_at(X, i, j);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_swap_at(int *X, int i, int j)
{
  int foo;
  foo=X[i];
  X[i]=X[j];
  X[j]=foo;
}

// x[i] <=> x[I[i]]
/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_swap_index(n, x, I);
 @endcode
 @see ivec_allocate(), ivec_copy_index(), ivec_copy(), ivec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_swap_index(n, x, I);
 @endcode
 @see ivec_allocate(), ivec_copy_index(), ivec_copy(), ivec_free()
 @endif
 */
void ivec_swap_index(int n, int *x, int *I)
{
  int *y=NULL;
  y=ivec_allocate(n);
  ivec_copy_index(n,y,x,I);
  ivec_copy(n,x,y);
  y=ivec_free(y);
}

///////////////////////////////////////////////////////////////////////

// X[0]=X[n-1]; X[1]=X[n-2]; X[2]=X[n-3]; ...
/**
 @if en
 @brief Reverse the element order in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_reverse(n, x);
 @endcode
 @see ivec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_reverse(n, x);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_reverse(int n, int *x)
{
  int i;
  int a;
  for(i=0; i<n/2; i++){
    a=x[i];
    x[i]=x[n-i-1];
    x[n-i-1]=a;
  }
}

/**
 @if en
 @brief Gather X[I[i]] into X[i] using a temporary.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_relocate(n, X, I);
 @endcode
 @see ivec_allocate(), ivec_copy(), ivec_free()
 @else
 @brief 一時領域を使い X[I[i]] を X[i] に格納。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_relocate(n, X, I);
 @endcode
 @see ivec_allocate(), ivec_copy(), ivec_free()
 @endif
 */
void ivec_relocate(int n, int *X, int *I)
{
  int i,*Y=NULL;
  Y=ivec_allocate(n);
  ivec_copy(n,Y,X);
  for(i=0; i<n; i++) X[i]=Y[I[i]];
  Y=ivec_free(Y);
}

// Y=X
/**
 @if en
 @brief Copy entries from the source.
 @param[in] n Dimension n.
 @param[out] Y Result storage for Y.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_copy(n, Y, X);
 @endcode
 @see ivec.c
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] Y 結果 Y の格納先。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_copy(n, Y, X);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_copy(int n, int *Y, int *X)
{
  int i;
  for(i=0; i<n; i++) Y[i]=X[i];
}

// Y[i]=X[I[i]], 0<=i<n
/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] Y Result storage for Y.
 @param[in] X Input X.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_copy_index(n, Y, X, I);
 @endcode
 @see ivec.c
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] Y 結果 Y の格納先。
 @param[in] X 入力 X。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_copy_index(n, Y, X, I);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_copy_index(int n, int *Y, int *X, int *I)
{
  int i;
  for(i=0; i<n; i++) Y[i]=X[I[i]];
}

// x <=> y
/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] y Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_swap(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_swap(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_swap(int n, int *x, int *y)
{
  int i;
  int value;
  for(i=0; i<n; i++){
    value=x[i];
    x[i]=y[i];
    y[i]=value;
  }
}

// X[0]=0; X[1]=1; X[2]=2; ...; X[n-1]=n-1
/**
 @if en
 @brief Fill with successive grid indices.
 @param[in] n Dimension n.
 @param[out] X Result storage for X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_set_grid(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 連続した格子番号を格納。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_set_grid(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_set_grid(int n, int *X)
{
  int i;
  for(i=0; i<n; i++) X[i]=i;
}

// X=ones(n,1)*a
/**
 @if en
 @brief Assign the same value throughout.
 @param[in] n Dimension n.
 @param[out] X Result storage for X.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_set_all(n, X, a);
 @endcode
 @see ivec.c
 @else
 @brief 同一の値で埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_set_all(n, X, a);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_set_all(int n, int *X, int a)
{
  int i;
  for(i=0; i<n; i++) X[i]=a;
}

// X=ones(n,1)
/**
 @if en
 @brief Fill with ones.
 @param[in] n Dimension n.
 @param[out] X Result storage for X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_set_ones(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_set_ones(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_set_ones(int n, int *X)
{
  int i;
  for(i=0;i<n;i++) X[i]=1;
}

// X=zeros(n,1)
/**
 @if en
 @brief Fill with zeros.
 @param[in] n Dimension n.
 @param[out] X Result storage for X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_set_zeros(n, X);
 @endcode
 @see ivec.c
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_set_zeros(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_set_zeros(int n, int *X)
{
  int i;
  for(i=0; i<n; i++) X[i]=0;
}

// x=rand(n,1)
/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=(int)((((double)genrand_int32())/0xffffffff)*(a1-a0)+a0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a0 Shared across iterations.
 @param[in] a1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow genrand_int32().
 @code{.c}
 ivec_set_rand(n, x, a0, a1);
 @endcode
 @see genrand_int32()
 @else
 @brief `0 <= i < n` の各添字で `x[i]=(int)((((double)genrand_int32())/0xffffffff)*(a1-a0)+a0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a0 全反復で共通の入力。
 @param[in] a1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは genrand_int32() に従う。
 @code{.c}
 ivec_set_rand(n, x, a0, a1);
 @endcode
 @see genrand_int32()
 @endif
 */
void ivec_set_rand(int n, int *x, int a0, int a1)
{
  int i;
  for(i=0; i<n; i++){
    x[i]=(int)((((double)genrand_int32())/0xffffffff)*(a1-a0)+a0);
  }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=atoi(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. No MPFR rounding mode is set here.
 @code{.c}
 ivec_set_s(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=atoi(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 ivec_set_s(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void ivec_set_s(int n, int *y, char **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=atoi(x[i]); }
}


/////////////////////////////////////////

// y=char(x)
/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 ivec_get_s(n, y, x);
 @endcode
 @see char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 ivec_get_s(n, y, x);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void ivec_get_s(int n, char **y, int *x)
{
  int i;
  if(x==NULL){ return; }
  for(i=0; i<n; i++){ y[i]=char_renew_sprintf(y[i],NULL,"%d",x[i]); }
}

///////////////////////////////////////////

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with ivec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `libis_checked_storage(1,n,sizeof(int))`.
 @code{.c}
 int * result = ivec_allocate(n);
 @endcode
 @see ivec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、ivec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `libis_checked_storage(1,n,sizeof(int))`。
 @code{.c}
 int * result = ivec_allocate(n);
 @endcode
 @see ivec.c
 @endif
 */
int *ivec_allocate(int n)
{
  return libis_checked_storage(1,n,sizeof(int));
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with ivec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `x`.
 @code{.c}
 int * result = ivec_allocate_clone(n, y);
 @endcode
 @see ivec_allocate(), ivec_copy()
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、ivec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `x`。
 @code{.c}
 int * result = ivec_allocate_clone(n, y);
 @endcode
 @see ivec_allocate(), ivec_copy()
 @endif
 */
int *ivec_allocate_clone(int n, int *y)
{
  int *x=NULL;
  x=ivec_allocate(n);
  ivec_copy(n,x,y);
  return x;
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `x=NULL`.
 @code{.c}
 int * result = ivec_free(x);
 @endcode
 @see ivec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `x=NULL`。
 @code{.c}
 int * result = ivec_free(x);
 @endcode
 @see ivec.c
 @endif
 */
int *ivec_free(int *x)
{
  if(x==NULL) return NULL;
  free(x);
  return x=NULL;
}

//////////////////////////////////////////////////////////////////

// y+=x
/**
 @if en
 @brief Add to the destination.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_add(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先に加算。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_add(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_add(int n, int *y, int *x)
{
  int i;
  for(i=0; i<n; i++) y[i]+=x[i];
}

// y+=x
/**
 @if en
 @brief Add to the destination.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_add_scalar(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先に加算。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_add_scalar(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_add_scalar(int n, int *y, int x)
{
  int i;
  for(i=0; i<n; i++) y[i]+=x;
}

//////////////////////////////////////////////////////////////////

// y-=x
/**
 @if en
 @brief Subtract from the destination.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_sub(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先から減算。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_sub(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_sub(int n, int *y, int *x)
{
  int i;
  for(i=0; i<n; i++) y[i]-=x[i];
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Write entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] sep Separator.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 ivec_put(n, x, sep);
 @endcode
 @see ivec.c
 @else
 @brief 要素を出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] sep 区切り文字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_put(n, x, sep);
 @endcode
 @see ivec.c
 @endif
 */
void ivec_put(int n, int *x, char *sep)
{
  int i;
  for(i=0; i<n; i++){
    if(i>0){ if(sep==NULL){ printf(" "); }else{ printf("%s",sep); }}
    printf("%d",x[i]);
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
 ivec_print(n, x, name);
 @endcode
 @see svec_allocate(), ivec_get_s(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 ivec_print(n, x, name);
 @endcode
 @see svec_allocate(), ivec_get_s(), svec_print(), svec_free()
 @endif
 */
void ivec_print(int n, int *x, char *name)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  ivec_get_s(n,s,x);
  svec_print(n,s,name);
  s=svec_free(n,s);
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 ivec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see ivec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 ivec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see ivec.c
 @endif
 */
void ivec_save(int n, int *x, int offset, char *fmt, ...)
{
  int i;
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
  for(i=0; i<n; i++){
    fprintf(fid,"%d\t%d\n",i+offset,x[i]);
  }
  // close
  fclose(fid);
  fprintf(stderr,"saved: %s\n",fname);
}



//EOF
