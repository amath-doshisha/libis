/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include <math.h>
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_ivec.h"
#include"is_svec.h"
#include"mt19937ar.h"

static int clamp_integer(long long value)
{
  return value>INT_MAX ? INT_MAX : value<INT_MIN ? INT_MIN : (int)value;
}

/**
 @if en
 @brief Scale entries by a. The final result is clamped to the int range.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_scale(n, x, a);
 @endcode
 @see ivec.c
 @else
 @brief 各要素を a 倍。 最終結果を int の範囲に制限する。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_scale(n, x, a);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_scale(int n, int *x, int a)
{
  int i;
  for(i=0; i<n; i++) x[i]=clamp_integer((long long)x[i]*a);
}

// X!=Y
/**
 @if en
 @brief Test any difference.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @param[in] Y Input Y.
 @return 1 if any elements differ, 0 otherwise. Nonpositive n gives 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_ne(n, X, Y);
 @endcode
 @see ivec.c
 @else
 @brief 少なくとも一つ異なるか判定。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] Y 入力 Y。
 @return 異なる要素があれば 1、それ以外は 0。n が 0 以下なら 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_ne(n, X, Y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_ne(int n, int *X, int *Y)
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
 @return 1 for equal vectors, including n = 0. Otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_eq(n, X, Y);
 @endcode
 @see ivec.c
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] Y 入力 Y。
 @return 等しければ 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_eq(n, X, Y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_eq(int n, int *X, int *Y)
{
  int i;
  if(n<0){ return 0; }
  for(i=0; i<n; i++){
    if(X[i]!=Y[i]){ return 0; }
  }
  return 1;
}

// X<=>Y
/**
 @if en
 @brief Compare entries in storage order.
 @param[in] n Length of X.
 @param[in] X Input X.
 @param[in] m Length of Y.
 @param[in] Y Input Y.
 @return −1, 0 or 1 for lexicographically smaller, equal or greater X. A proper prefix is smaller.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_cmp(n, X, m, Y);
 @endcode
 @see ivec.c
 @else
 @brief 格納順に要素を比較。
 @param[in] n X の長さ。
 @param[in] X 入力 X。
 @param[in] m Y の長さ。
 @param[in] Y 入力 Y。
 @return 辞書順で X が Y より小さいとき −1、等しいとき 0、大きいとき 1。一方が他方の先頭部分なら短い方が小さい。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_cmp(n, X, m, Y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_cmp(int n, int *X, int m, int *Y)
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
 @brief Compare every x[i] with the same integer y using `>`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if every comparison holds, including an empty input. Otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_all_gt(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief すべての x[i] を同じ整数 y と `>` で比較する。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 空の場合を含めすべての比較が真なら 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_all_gt(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_all_gt(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]<=y){ value=0; } }
  return value;
}

// x[i]>=y for all i
/**
 @if en
 @brief Compare every x[i] with the same integer y using `>=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if every comparison holds, including an empty input. Otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_all_ge(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief すべての x[i] を同じ整数 y と `>=` で比較する。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 空の場合を含めすべての比較が真なら 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_all_ge(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_all_ge(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]<y){ value=0; } }
  return value;
}

// x[i]<y for all i
/**
 @if en
 @brief Compare every x[i] with the same integer y using `<`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if every comparison holds, including an empty input. Otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_all_lt(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief すべての x[i] を同じ整数 y と `<` で比較する。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 空の場合を含めすべての比較が真なら 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_all_lt(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_all_lt(int n, int *x, int y)
{
  int value=1,i;
  for(i=0; value==1 && i<n; i++){ if(x[i]>=y){ value=0; } }
  return value;
}

// x[i]<=y for all i
/**
 @if en
 @brief Compare every x[i] with the same integer y using `<=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if every comparison holds, including an empty input. Otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_all_le(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief すべての x[i] を同じ整数 y と `<=` で比較する。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 空の場合を含めすべての比較が真なら 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_all_le(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_all_le(int n, int *x, int y)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_first_index_if(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と等しい最初の添字。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return 0 始まりの添字。なければ −1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_first_index_if(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_first_index_if(int n, int *X, int value)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_first_index_if_not(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と異なる最初の添字。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return 0 始まりの添字。なければ −1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_first_index_if_not(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_first_index_if_not(int n, int *X, int value)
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
 @param[in] n Number of elements.
 @param[in] X Input X.
 @param[in] value Input value.
 @param[out] pm Number of matching indices.
 @return Owned array of zero-based indices in ascending order, or NULL if none match. Release with libis_ivec_free().
 @details Pass a writable count pointer pm. Allocation failure for a positive count invokes LIBIS_FAIL.
 @code{.c}
 int* result = libis_ivec_allocate_index_if(n, X, value, pm);
 @endcode
 @see libis_ivec_count_if(), libis_ivec_allocate()
 @else
 @brief X[i] が value と等しい添字を列挙。
 @param[in] n 要素数。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @param[out] pm 該当する添字の個数。
 @return 該当する 0 始まりの添字を昇順に格納した配列。該当なしなら NULL。libis_ivec_free() で解放する。
 @details 個数の書き込み先 pm を渡す。該当数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 int* result = libis_ivec_allocate_index_if(n, X, value, pm);
 @endcode
 @see libis_ivec_count_if(), libis_ivec_allocate()
 @endif
 */
int* libis_ivec_allocate_index_if(int n, int *X, int value, int *pm)
{
  int i,j,m,*I=NULL;
  m=libis_ivec_count_if(n,X,value); (*pm)=m;
  if(m<=0){ I=NULL; }
  else{
    I=libis_ivec_allocate(m);
    for(i=0,j=0; i<n; i++){
      if(X[i]==value) I[j++]=i;
    }
  }
  return I;
}

/**
 @if en
 @brief Collect indices with X[i] != value.
 @param[in] n Number of elements.
 @param[in] X Input X.
 @param[in] value Input value.
 @param[out] pm Number of matching indices.
 @return Owned array of zero-based indices in ascending order, or NULL if none match. Release with libis_ivec_free().
 @details Pass a writable count pointer pm. Allocation failure for a positive count invokes LIBIS_FAIL.
 @code{.c}
 int* result = libis_ivec_allocate_index_if_not(n, X, value, pm);
 @endcode
 @see libis_ivec_count_if_not(), libis_ivec_allocate()
 @else
 @brief X[i] が value と異なる添字を列挙。
 @param[in] n 要素数。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @param[out] pm 該当する添字の個数。
 @return 該当する 0 始まりの添字を昇順に格納した配列。該当なしなら NULL。libis_ivec_free() で解放する。
 @details 個数の書き込み先 pm を渡す。該当数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 int* result = libis_ivec_allocate_index_if_not(n, X, value, pm);
 @endcode
 @see libis_ivec_count_if_not(), libis_ivec_allocate()
 @endif
 */
int* libis_ivec_allocate_index_if_not(int n, int *X, int value, int *pm)
{
  int i,j,m,*I=NULL;
  m=libis_ivec_count_if_not(n,X,value); (*pm)=m;
  if(m<=0){ I=NULL; }
  else{
    I=libis_ivec_allocate(m);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_count_if(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と等しい要素数。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return value と等しい要素数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_count_if(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_count_if(int n, int *X, int value)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_count_if_not(n, X, value);
 @endcode
 @see ivec.c
 @else
 @brief value と異なる要素数。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @param[in] value 入力 value。
 @return value と異なる要素数（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_count_if_not(n, X, value);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_count_if_not(int n, int *X, int value)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_max(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] X 入力 X。
 @return 最大要素（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_max(n, X);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_max(int n, int *X)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_min(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] X 入力 X。
 @return 最小要素（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_min(n, X);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_min(int n, int *X)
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
 @brief Sum the entries. The final result is clamped to the int range.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum the entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here.
 @code{.c}
 int result = libis_ivec_sum(n, x);
 @endcode
 @see ivec.c
 @else
 @brief 要素の総和。 最終結果を int の範囲に制限する。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。
 @code{.c}
 int result = libis_ivec_sum(n, x);
 @endcode
 @see ivec.c
 @endif
 */
int libis_ivec_sum(int n, int *x)
{
  long long value=0;
  int i;
  for(i=0; i<n; i++) value+=x[i];
  return clamp_integer(value);
}

// sum(x)/n
/**
 @if en
 @brief Arithmetic mean, sum divided by n. Use the full sum before division. Empty input yields NaN.
 @param[in] n Number of elements. A nonpositive length gives NaN.
 @param[in] x Input x.
 @return Sum accumulated in long long and divided by n in double precision, or NaN if n ≤ 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_daverage_ivec(n, x);
 @endcode
 @see ivec.c
 @else
 @brief 算術平均（総和を n で除算）。 合計を int に制限せずに割る。空入力は NaN。
 @param[in] n 要素数。0 以下なら NaN を返す。
 @param[in] x 入力 x。
 @return long long で求めた和を double 精度で n で割った値。n が 0 以下なら NaN。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_daverage_ivec(n, x);
 @endcode
 @see ivec.c
 @endif
 */
double libis_daverage_ivec(int n, int *x)
{
  long long total=0;
  if(n<=0) return NAN;
  for(int i=0;i<n;i++) total+=x[i];
  return (double)total/n;
}


//////////////////////////////////////////////////////////////////////////////////////////

// sort X as X[0] <= X[1] <= X[2] <= ... <= X[n-1]
// NULL omits the permutation.
// if I!=NULL, then I is stored with sorted indexes
/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_sort(n, X, I);
 @endcode
 @see libis_ivec_set_grid(), libis_ivec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_sort(n, X, I);
 @endcode
 @see libis_ivec_set_grid(), libis_ivec_quick_sort()
 @endif
 */
void libis_ivec_sort(int n, int *X, int *I)
{
  if(I!=NULL){ libis_ivec_set_grid(n,I); }
  libis_ivec_quick_sort(n,X,I,0,n-1);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[in,out] I Optional initialized index array of length n. The same swaps are applied to it. Pass NULL to omit.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_quick_sort(n, X, I, left, right);
 @endcode
 @see libis_ivec_swap_at()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[in,out] I 長さ n の初期化済み添字配列。同じ交換を施す。省略時は NULL。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_quick_sort(n, X, I, left, right);
 @endcode
 @see libis_ivec_swap_at()
 @endif
 */
void libis_ivec_quick_sort(int n, int *X, int *I, int left, int right)
{
  int i,last;
  /* Recurse only on the shorter partition to bound stack use. */
  while(left<right){
    int pivot=left+(right-left)/2;
    libis_ivec_swap_at(X,left,pivot);
    if(I!=NULL) libis_ivec_swap_at(I,left,pivot);
    last=left;
    for(i=left+1; i<=right; i++){
      if(X[i]<X[left]){
        ++last;
        libis_ivec_swap_at(X,last,i);
        if(I!=NULL) libis_ivec_swap_at(I,last,i);
      }
    }
    libis_ivec_swap_at(X,left,last);
    if(I!=NULL) libis_ivec_swap_at(I,left,last);
    if(last-left<right-last){
      libis_ivec_quick_sort(n,X,I,left,last-1);
      left=last+1;
    }else{
      libis_ivec_quick_sort(n,X,I,last+1,right);
      right=last-1;
    }
  }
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
 libis_ivec_sort_index(I, n, X);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy(), libis_ivec_sort(), libis_ivec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_sort_index(I, n, X);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy(), libis_ivec_sort(), libis_ivec_free()
 @endif
 */
void libis_ivec_sort_index(int *I, int n, int *X)
{
  int *Y=NULL;
  Y=libis_ivec_allocate(n);
  libis_ivec_copy(n,Y,X);
  libis_ivec_sort(n,Y,I);
  Y=libis_ivec_free(Y);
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
 libis_ivec_swap_at(X, i, j);
 @endcode
 @see ivec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] X 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_swap_at(X, i, j);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_swap_at(int *X, int i, int j)
{
  int foo;
  foo=X[i];
  X[i]=X[j];
  X[j]=foo;
}

// x[i] takes the original value at x[I[i]].
/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Index vector of length n. Assign x[i] from the original x[I[i]].
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_swap_index(n, x, I);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy_index(), libis_ivec_copy(), libis_ivec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 長さ n の添字配列。元の x[I[i]] を x[i] に代入する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_swap_index(n, x, I);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy_index(), libis_ivec_copy(), libis_ivec_free()
 @endif
 */
void libis_ivec_swap_index(int n, int *x, int *I)
{
  int *y=NULL;
  y=libis_ivec_allocate(n);
  libis_ivec_copy_index(n,y,x,I);
  libis_ivec_copy(n,x,y);
  y=libis_ivec_free(y);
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
 libis_ivec_reverse(n, x);
 @endcode
 @see ivec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_reverse(n, x);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_reverse(int n, int *x)
{
  int i;
  int a;
  for(i=0; i<n/2; i++){
    a=x[i];
    x[i]=x[n-i-1];
    x[n-i-1]=a;
  }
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
 libis_ivec_copy(n, Y, X);
 @endcode
 @see ivec.c
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] Y 結果 Y の格納先。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_copy(n, Y, X);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_copy(int n, int *Y, int *X)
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
 libis_ivec_copy_index(n, Y, X, I);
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
 libis_ivec_copy_index(n, Y, X, I);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_copy_index(int n, int *Y, int *X, int *I)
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
 libis_ivec_swap(n, x, y);
 @endcode
 @see ivec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_swap(n, x, y);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_swap(int n, int *x, int *y)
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
 libis_ivec_set_grid(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 連続した格子番号を格納。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_set_grid(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_set_grid(int n, int *X)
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
 libis_ivec_set_all(n, X, a);
 @endcode
 @see ivec.c
 @else
 @brief 同一の値で埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_set_all(n, X, a);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_set_all(int n, int *X, int a)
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
 libis_ivec_set_ones(n, X);
 @endcode
 @see ivec.c
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_set_ones(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_set_ones(int n, int *X)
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
 libis_ivec_set_zeros(n, X);
 @endcode
 @see ivec.c
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] X 結果 X の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_set_zeros(n, X);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_set_zeros(int n, int *X)
{
  int i;
  for(i=0; i<n; i++) X[i]=0;
}

// Interpolate between a0 and a1 and truncate toward zero.
/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=(int)((((double)libis_genrand_int32())/0xffffffff)*((double)a1-a0)+a0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a0 Shared across iterations.
 @param[in] a1 Shared across iterations.
 @details Use a new 32-bit draw for each element. Interpolate between a0 and a1 in double precision including both endpoints, then truncate toward zero. The resulting integers need not be uniformly distributed. No return value.
 @code{.c}
 libis_ivec_set_rand(n, x, a0, a1);
 @endcode
 @see libis_genrand_int32()
 @else
 @brief `0 <= i < n` の各添字で `x[i]=(int)((((double)libis_genrand_int32())/0xffffffff)*((double)a1-a0)+a0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a0 全反復で共通の入力。
 @param[in] a1 全反復で共通の入力。
 @details 要素ごとに新しい 32 ビット乱数を使う。両端を含む a0 と a1 の間を double 精度で線形補間し、ゼロ方向に切り捨てる。結果の整数は一様分布とは限らない。戻り値なし。
 @code{.c}
 libis_ivec_set_rand(n, x, a0, a1);
 @endcode
 @see libis_genrand_int32()
 @endif
 */
void libis_ivec_set_rand(int n, int *x, int a0, int a1)
{
  int i;
  for(i=0; i<n; i++){
    x[i]=(int)((((double)libis_genrand_int32())/0xffffffff)*((double)a1-a0)+a0);
  }
}

// y=x
/**
 @if en
 @brief Parse a decimal integer prefix. Clamp to int range. Missing or invalid entries yield zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input strings or NULL entries. Leading whitespace and an optional sign are accepted.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. No MPFR rounding mode is set here.
 @code{.c}
 libis_ivec_set_svec(n, y, x);
 @endcode
 @see C standard library strtol.
 @else
 @brief 先頭の十進整数を int の範囲に制限して読み取る。未設定・変換不能なら零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 入力文字列または NULL の配列。先頭の空白と符号を許す。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 このループ自体は MPFR の丸めモードを設定しない。
 @code{.c}
 libis_ivec_set_svec(n, y, x);
 @endcode
 @see C 標準ライブラリの strtol。
 @endif
 */
void libis_ivec_set_svec(int n, int *y, char **x)
{
  int i;
  for(i=0; i<n; i++){ long a=x[i] ? strtol(x[i],NULL,10) : 0; y[i]=a>INT_MAX ? INT_MAX : a<INT_MIN ? INT_MIN : (int)a; }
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
 libis_ivec_get_svec(n, y, x);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_ivec_get_svec(n, y, x);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_ivec_get_svec(int n, char **y, int *x)
{
  int i;
  if(x==NULL){ return; }
  for(i=0; i<n; i++){ y[i]=libis_char_renew_sprintf(y[i],NULL,"%d",x[i]); }
}

///////////////////////////////////////////

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @return Owned storage. Check for NULL and release with libis_ivec_free().
 @details Entries are uninitialized. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 int * result = libis_ivec_allocate(n);
 @endcode
 @see ivec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @return 呼出側所有。NULL を確認し、libis_ivec_free() で解放する。
 @details 要素は未初期化。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int * result = libis_ivec_allocate(n);
 @endcode
 @see ivec.c
 @endif
 */
int *libis_ivec_allocate(int n)
{
  return libis_checked_storage(1,n,sizeof(int));
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with libis_ivec_free().
 @details Copy n values to independent storage. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 int * result = libis_ivec_allocate_clone(n, y);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy()
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、libis_ivec_free() で解放する。
 @details n 個の値を独立した領域に複製する。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int * result = libis_ivec_allocate_clone(n, y);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_copy()
 @endif
 */
int *libis_ivec_allocate_clone(int n, int *y)
{
  int *x=NULL;
  x=libis_ivec_allocate(n);
  libis_ivec_copy(n,x,y);
  return x;
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation or NULL. Assign the return value to the caller’s pointer to clear it.
 @code{.c}
 int * result = libis_ivec_free(x);
 @endcode
 @see ivec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保した領域または NULL を渡す。呼出側のポインタを NULL にするには戻り値を代入する。
 @code{.c}
 int * result = libis_ivec_free(x);
 @endcode
 @see ivec.c
 @endif
 */
int *libis_ivec_free(int *x)
{
  if(x==NULL) return NULL;
  free(x);
  return x=NULL;
}

//////////////////////////////////////////////////////////////////

// y+=x
/**
 @if en
 @brief Add to the destination. The final result is clamped to the int range.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_add(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先に加算。 最終結果を int の範囲に制限する。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_add(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_add(int n, int *y, int *x)
{
  int i;
  for(i=0; i<n; i++) y[i]=clamp_integer((long long)y[i]+x[i]);
}

// y+=x
/**
 @if en
 @brief Add to the destination. The final result is clamped to the int range.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_add_scalar(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先に加算。 最終結果を int の範囲に制限する。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_add_scalar(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_add_scalar(int n, int *y, int x)
{
  int i;
  for(i=0; i<n; i++) y[i]=clamp_integer((long long)y[i]+x);
}

//////////////////////////////////////////////////////////////////

// y-=x
/**
 @if en
 @brief Subtract from the destination. The final result is clamped to the int range.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_sub(n, y, x);
 @endcode
 @see ivec.c
 @else
 @brief 出力先から減算。 最終結果を int の範囲に制限する。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_sub(n, y, x);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_sub(int n, int *y, int *x)
{
  int i;
  for(i=0; i<n; i++) y[i]=clamp_integer((long long)y[i]-x[i]);
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Write entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] sep Separator string between entries. NULL selects a single space. No final newline.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. No return value.
 @code{.c}
 libis_ivec_put(n, x, sep);
 @endcode
 @see ivec.c
 @else
 @brief 要素を出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] sep 要素間の区切り文字列。NULL なら空白 1 個。末尾の改行なし。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_put(n, x, sep);
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_put(int n, int *x, char *sep)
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
 libis_ivec_print(n, x, name);
 @endcode
 @see libis_svec_allocate(), libis_ivec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り値なし。
 @code{.c}
 libis_ivec_print(n, x, name);
 @endcode
 @see libis_svec_allocate(), libis_ivec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_ivec_print(int n, int *x, char *name)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_ivec_get_svec(n,s,x);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Write i+offset before x[i] on each line.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_ivec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see ivec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 各行で x[i] の前に i+offset を書く。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_ivec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see ivec.c
 @endif
 */
void libis_ivec_save(int n, int *x, int offset, char *fmt, ...)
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
    ERROR_EXIT("Cannot open file: %s\n",fname);
  }
  // loop
  for(i=0; i<n; i++){
    if(fprintf(fid,"%lld\t%d\n",(long long)i+offset,x[i])<0){ LIBIS_FAIL(); }
  }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
  fprintf(stderr,"saved: %s\n",fname);
}



//EOF
