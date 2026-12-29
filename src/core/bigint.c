/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_bigint.h"
#include"is_strings.h"

////////////////////////////////////////

// x=(bigint)value
/**
 @if en
 @brief Store numerator divided by denominator.
 @param[in,out] x Initialized destination.
 @param[in] value Input value.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 rset_bi(x, value);
 @endcode
 @see rdiv_rr()
 @else
 @brief 分子を分母で割った値を格納。
 @param[in,out] x 初期化済みの格納先。
 @param[in] value 入力 value。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 rset_bi(x, value);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rset_bi(rmulti *x, bigint *value)
{
  rdiv_rr(x,BIGINT_NUM(value),BIGINT_DEN(value));
}

////////////////////////////////////////

/**
 @if en
 @brief Allocate numerator and denominator.
 @return Owned rational. Release with bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `x`.
 @code{.c}
 bigint * result = bigint_allocate();
 @endcode
 @see rallocate_prec()
 @else
 @brief 分子・分母を確保。
 @return 所有する有理数。bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `x`。
 @code{.c}
 bigint * result = bigint_allocate();
 @endcode
 @see rallocate_prec()
 @endif
 */
bigint *bigint_allocate(void)
{
  bigint *x=NULL;
  x=(bigint*)malloc(sizeof(bigint));
  BIGINT_NUM(x)=rallocate_prec(BIGINT_DEFAULT_PREC);
  BIGINT_DEN(x)=rallocate_prec(BIGINT_DEFAULT_PREC);
  return x;
}

/**
 @if en
 @brief Create a rational from integer numerator and denominator.
 @param[in] num Input num.
 @param[in] den Input den.
 @return Owned rational. Release with bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `x`.
 @code{.c}
 bigint * result = bigint_allocate_int(num, den);
 @endcode
 @see bigint_allocate(), bigint_set_int()
 @else
 @brief 整数の分子と分母で有理数を生成。
 @param[in] num 入力 num。
 @param[in] den 入力 den。
 @return 所有する有理数。bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `x`。
 @code{.c}
 bigint * result = bigint_allocate_int(num, den);
 @endcode
 @see bigint_allocate(), bigint_set_int()
 @endif
 */
bigint *bigint_allocate_int(int num, int den)
{
  bigint *x=NULL;
  x=bigint_allocate();
  bigint_set_int(x,num,den);
  return x;
}

/**
 @if en
 @brief Create a rational from two strings.
 @param[in] num Input num.
 @param[in] den Input den.
 @return Owned rational. Release with bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `x`.
 @code{.c}
 bigint * result = bigint_allocate_str(num, den);
 @endcode
 @see bigint_allocate(), bigint_set_str()
 @else
 @brief 二つの文字列から有理数を生成。
 @param[in] num 入力 num。
 @param[in] den 入力 den。
 @return 所有する有理数。bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `x`。
 @code{.c}
 bigint * result = bigint_allocate_str(num, den);
 @endcode
 @see bigint_allocate(), bigint_set_str()
 @endif
 */
bigint *bigint_allocate_str(char *num, char *den)
{
  bigint *x=NULL;
  x=bigint_allocate();
  bigint_set_str(x,num,den);
  return x;
}

/**
 @if en
 @brief Parse a rational expression into a new value.
 @param[in] str NUL-terminated text.
 @return Owned rational. Release with bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `x`.
 @code{.c}
 bigint * result = bigint_allocate_script(str);
 @endcode
 @see bigint_allocate(), bigint_set_script()
 @else
 @brief 有理式を読み新規の値を生成。
 @param[in] str NUL 終端文字列。
 @return 所有する有理数。bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `x`。
 @code{.c}
 bigint * result = bigint_allocate_script(str);
 @endcode
 @see bigint_allocate(), bigint_set_script()
 @endif
 */
bigint *bigint_allocate_script(char *str)
{
  bigint *x=NULL;
  x=bigint_allocate();
  bigint_set_script(x,str);
  return x;
}

// y=x
/**
 @if en
 @brief Allocate a copy of x.
 @param[in] x Input x.
 @return Owned rational. Release with bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `y`.
 @code{.c}
 bigint * result = bigint_allocate_clone(x);
 @endcode
 @see rallocate_clone()
 @else
 @brief x の複製を確保。
 @param[in] x 入力 x。
 @return 所有する有理数。bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `y`。
 @code{.c}
 bigint * result = bigint_allocate_clone(x);
 @endcode
 @see rallocate_clone()
 @endif
 */
bigint *bigint_allocate_clone(bigint *x)
{
  bigint *y=NULL;
  y=(bigint*)malloc(sizeof(bigint));
  BIGINT_NUM(y)=rallocate_clone(BIGINT_NUM(x));
  BIGINT_DEN(y)=rallocate_clone(BIGINT_DEN(x));
  return y;
}

/**
 @if en
 @brief Normalize the rational, handling exceptional numerator and denominator values.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_check(x);
 @endcode
 @see ris_nan(), bigint_set_nan(), ris_zero(), bigint_set_inf(), bigint_set_zero()
 @else
 @brief 分子と分母の特殊値を処理して有理数を正規化。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_check(x);
 @endcode
 @see ris_nan(), bigint_set_nan(), ris_zero(), bigint_set_inf(), bigint_set_zero()
 @endif
 */
void bigint_check(bigint *x)
{
  int s=1,e;
  rmulti *gcd=NULL;
  // special cases
  if     (ris_nan(BIGINT_NUM(x))  || ris_nan(BIGINT_DEN(x)))  { bigint_set_nan(x);  return; }
  else if(ris_zero(BIGINT_NUM(x)) && ris_zero(BIGINT_DEN(x))) { bigint_set_nan(x);  return; }
  else if(ris_zero(BIGINT_DEN(x)))                            { bigint_set_inf(x);  return; }
  else if(ris_zero(BIGINT_NUM(x)))                            { bigint_set_zero(x); return; }
  else if(eq_rr(BIGINT_NUM(x),BIGINT_DEN(x)))                   { bigint_set_one(x);  return; }
  // check sgn
  if(rget_sgn(BIGINT_NUM(x))<0)                               { s*=-1; rneg_r(BIGINT_NUM(x),BIGINT_NUM(x)); }
  if(rget_sgn(BIGINT_DEN(x))<0)                               { s*=-1; rneg_r(BIGINT_DEN(x),BIGINT_DEN(x)); }  
  // check common factors
  gcd=rallocate_prec(MAX2(rget_prec(BIGINT_NUM(x)),rget_prec(BIGINT_DEN(x))));
  bigint_gcd(gcd,BIGINT_NUM(x),BIGINT_DEN(x));
  if(!ris_zero(gcd) && !eq_rd(gcd,1)){
    if((e=rdiv_rr_rouding_check(BIGINT_NUM(x),BIGINT_NUM(x),gcd))!=0){ ERROR_AT; LIBIS_FAIL(); }
    if((e=rdiv_rr_rouding_check(BIGINT_DEN(x),BIGINT_DEN(x),gcd))!=0){ ERROR_AT; LIBIS_FAIL(); }
  }
  // set sgn
  if(s<0){ rneg_r(BIGINT_NUM(x),BIGINT_NUM(x)); }
  // done
  gcd=rmfree(gcd);
}

/**
 @if en
 @brief Compute a common divisor, returning zero for n0 equal to zero.
 @param[in,out] gcd Initialized destination.
 @param[in] m0 Input m0.
 @param[in] n0 Input n0.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_gcd(gcd, m0, n0);
 @endcode
 @see ris_zero(), rset_i(), eq_rd(), lt_rr(), eq_rr()
 @else
 @brief 最大公約数の計算。n0 がゼロならゼロを格納。
 @param[in,out] gcd 初期化済みの格納先。
 @param[in] m0 入力 m0。
 @param[in] n0 入力 n0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_gcd(gcd, m0, n0);
 @endcode
 @see ris_zero(), rset_i(), eq_rd(), lt_rr(), eq_rr()
 @endif
 */
void bigint_gcd(rmulti *gcd, rmulti *m0, rmulti *n0)
{
  rmulti *q=NULL,*r=NULL,*m=NULL,*n=NULL;
  if(ris_zero(n0))    { rset_i(gcd,0); return; }
  if(eq_rd(n0,1))     { rset_i(gcd,1); return; }
  if     (lt_rr(m0,n0)) { bigint_gcd(gcd,n0,m0); return; }
  if(eq_rr(m0,n0))      { rclone_r(gcd,n0); return; }
  r=rallocate_prec(rget_prec(m0));
  q=rallocate_prec(rget_prec(m0));
  m=rallocate_prec(rget_prec(m0));
  n=rallocate_prec(rget_prec(n0));
  rclone_r(m,m0);                   // m:=m0
  rclone_r(n,n0);                   // n:=n0
  do{                             // repeat
    rdiv_rr(q,m,n); rfloor_r(q,q);     // q:=floor(m/n)
    rclone_r(r,m); rsub_mul_rr(r,q,n); // r:=m-q*n=m%n
    rclone_r(m,n);                  // m:=n
    rclone_r(n,r);                  // n:=r
  }while(!ris_zero(n));           // until n!=0
  rclone_r(gcd,m);                  // gcd:=m
  q=rmfree(q);
  r=rmfree(r);
  m=rmfree(m);
  n=rmfree(n);
}

/**
 @if en
 @brief Release numerator, denominator and container.
 @param[in] x Input x.
 @return NULL.
 @details All aliases become invalid. Return expressions include `NULL`, `x`.
 @code{.c}
 bigint * result = bigint_free(x);
 @endcode
 @see rmfree()
 @else
 @brief 分子・分母と本体を解放。
 @param[in] x 入力 x。
 @return NULL。
 @details 別名参照も無効になる。 戻り式の例は `NULL`, `x`。
 @code{.c}
 bigint * result = bigint_free(x);
 @endcode
 @see rmfree()
 @endif
 */
bigint *bigint_free(bigint *x)
{
  if(x==NULL){ return NULL; }
  BIGINT_NUM(x)=rmfree(BIGINT_NUM(x));
  BIGINT_DEN(x)=rmfree(BIGINT_DEN(x));
  free(x);
  x=NULL;
  return x;
}

////////////////////////////////////////////

/**
 @if en
 @brief Assign NaN.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_nan(x);
 @endcode
 @see rset_nan(), rset_i()
 @else
 @brief NaN の設定。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_nan(x);
 @endcode
 @see rset_nan(), rset_i()
 @endif
 */
void bigint_set_nan(bigint *x)
{
  rset_nan(BIGINT_NUM(x));
  rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Assign signed infinity.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_inf(x);
 @endcode
 @see rset_inf(), rget_sgn(), rset_i()
 @else
 @brief 符号付き無限大の設定。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_inf(x);
 @endcode
 @see rset_inf(), rget_sgn(), rset_i()
 @endif
 */
void bigint_set_inf(bigint *x)
{
  rset_inf(BIGINT_NUM(x),rget_sgn(BIGINT_NUM(x)));
  rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Assign zero.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_zero(x);
 @endcode
 @see rset_i()
 @else
 @brief ゼロの設定。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_zero(x);
 @endcode
 @see rset_i()
 @endif
 */
void bigint_set_zero(bigint *x)
{
  rset_i(BIGINT_NUM(x),0);
  rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Assign one.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_one(x);
 @endcode
 @see rset_i()
 @else
 @brief 1 の設定。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_one(x);
 @endcode
 @see rset_i()
 @endif
 */
void bigint_set_one(bigint *x)
{
  rset_i(BIGINT_NUM(x),1);
  rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Set x to num/den and normalize.
 @param[in,out] x Initialized destination.
 @param[in] num Input num.
 @param[in] den Input den.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_int(x, num, den);
 @endcode
 @see rset_i(), bigint_check()
 @else
 @brief x に num/den を設定し正規化。
 @param[in,out] x 初期化済みの格納先。
 @param[in] num 入力 num。
 @param[in] den 入力 den。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_int(x, num, den);
 @endcode
 @see rset_i(), bigint_check()
 @endif
 */
void bigint_set_int(bigint *x, int num, int den)
{
  rset_i(BIGINT_NUM(x),num);
  rset_i(BIGINT_DEN(x),den);
  bigint_check(x);
}

/**
 @if en
 @brief Read numerator and denominator from strings.
 @param[in,out] x Initialized destination.
 @param[in] num Input num.
 @param[in] den Input den.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_set_str(x, num, den);
 @endcode
 @see rround(), rset_s(), bigint_check()
 @else
 @brief 文字列から分子と分母を取得。
 @param[in,out] x 初期化済みの格納先。
 @param[in] num 入力 num。
 @param[in] den 入力 den。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_set_str(x, num, den);
 @endcode
 @see rround(), rset_s(), bigint_check()
 @endif
 */
void bigint_set_str(bigint *x, char *num, char *den)
{
  int p_num,p_den;
  p_num=(((int)(((int)strlen(num))/(log10(2.0))))/BIGINT_DEFAULT_PREC+1)*BIGINT_DEFAULT_PREC;
  p_den=(((int)(((int)strlen(den))/(log10(2.0))))/BIGINT_DEFAULT_PREC+1)*BIGINT_DEFAULT_PREC;
  rround(BIGINT_NUM(x),p_num);
  rround(BIGINT_DEN(x),p_den);
  rset_s(BIGINT_NUM(x),num);
  rset_s(BIGINT_DEN(x),den);
  bigint_check(x);
}

/**
 @if en
 @brief Parse a rational expression.
 @param[in,out] x Initialized destination.
 @param[in] str NUL-terminated text.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_set_script(x, str);
 @endcode
 @see strings_split(), bigint_set_str(), strings_del()
 @else
 @brief 有理式を構文解析。
 @param[in,out] x 初期化済みの格納先。
 @param[in] str NUL 終端文字列。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_set_script(x, str);
 @endcode
 @see strings_split(), bigint_set_str(), strings_del()
 @endif
 */
void bigint_set_script(bigint *x, char *str)
{
  strings *list=NULL;
  list=strings_split(str,"/",NULL,NULL," \t\n");
  if(list!=NULL && list->n==1){
    bigint_set_str(x,list->str[0],"1");
  }else if(list!=NULL && list->n==2){
    bigint_set_str(x,list->str[0],list->str[1]);
  }else{
    printf("Error in void bigint_set_script(bigint *x, char *str)\n");
    printf("str=%s",str);
    LIBIS_FAIL();
  }
  list=strings_del(list);
}


/**
 @if en
 @brief Convert a rational to a real interval.
 @param[in,out] z0 Initialized destination.
 @param[in,out] z1 Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 irset_bigint(z0, z1, x);
 @endcode
 @see mpfr_div()
 @else
 @brief 有理数を実区間に変換。
 @param[in,out] z0 初期化済みの格納先。
 @param[in,out] z1 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 irset_bigint(z0, z1, x);
 @endcode
 @see mpfr_div()
 @endif
 */
void irset_bigint(rmulti *z0, rmulti *z1, bigint *x)
{
  mpfr_div(z0,BIGINT_NUM(x),BIGINT_DEN(x),MPFR_RNDD); // lower bound
  mpfr_div(z1,BIGINT_NUM(x),BIGINT_DEN(x),MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Convert a rational to a complex interval.
 @param[in,out] z0 Initialized destination.
 @param[in,out] z1 Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 icset_bigint(z0, z1, x);
 @endcode
 @see irset_bigint(), irset_d()
 @else
 @brief 有理数を複素区間に変換。
 @param[in,out] z0 初期化済みの格納先。
 @param[in,out] z1 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 icset_bigint(z0, z1, x);
 @endcode
 @see irset_bigint(), irset_d()
 @endif
 */
void icset_bigint(cmulti *z0, cmulti *z1, bigint *x)
{
  irset_bigint(C_R(z0),C_R(z1),x);
  irset_d(C_I(z0),C_I(z1),0,0);
}


///////////////////////////////////////////////////////

// y=x
/**
 @if en
 @brief Copy value and precision.
 @param[in,out] y Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_clone(y, x);
 @endcode
 @see rclone_r()
 @else
 @brief 値と精度の複製。
 @param[in,out] y 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_clone(y, x);
 @endcode
 @see rclone_r()
 @endif
 */
void bigint_clone(bigint *y, bigint *x)
{
  rclone_r(BIGINT_NUM(y),BIGINT_NUM(x));
  rclone_r(BIGINT_DEN(y),BIGINT_DEN(x));
}

// x<->y
/**
 @if en
 @brief Exchange operands.
 @param[in,out] x Initialized destination.
 @param[in,out] y Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_swap(x, y);
 @endcode
 @see rswap()
 @else
 @brief 値の交換。
 @param[in,out] x 初期化済みの格納先。
 @param[in,out] y 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_swap(x, y);
 @endcode
 @see rswap()
 @endif
 */
void bigint_swap(bigint *x, bigint *y)
{
  rswap(BIGINT_NUM(x),BIGINT_NUM(y));
  rswap(BIGINT_DEN(x),BIGINT_DEN(y));
}

///////////////////////////////////////

// y=-x
/**
 @if en
 @brief Negate `-x`.
 @param[in,out] y Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_neg(y, x);
 @endcode
 @see bigint_clone(), rneg_r(), bigint_check()
 @else
 @brief 符号反転 `-x`。
 @param[in,out] y 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_neg(y, x);
 @endcode
 @see bigint_clone(), rneg_r(), bigint_check()
 @endif
 */
void bigint_neg(bigint *y, bigint *x)
{
  bigint_clone(y,x);
  rneg_r(BIGINT_NUM(y),BIGINT_NUM(y));
  bigint_check(y);
}

// z=x*y
/**
 @if en
 @brief Product `x * y`.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_mul(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), bigint_check(), bigint_clone(), bigint_free()
 @else
 @brief 積 `x * y`。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_mul(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), bigint_check(), bigint_clone(), bigint_free()
 @endif
 */
void bigint_mul(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=bigint_allocate();
  if((e=rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  bigint_check(a);
  bigint_clone(z,a);
  a=bigint_free(a);
}

// z=x/y
/**
 @if en
 @brief Quotient `x / y`.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_div(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), bigint_check(), bigint_clone(), bigint_free()
 @else
 @brief 商 `x / y`。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_div(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), bigint_check(), bigint_clone(), bigint_free()
 @endif
 */
void bigint_div(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=bigint_allocate();
  if((e=rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y))!=0)){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_NUM(y))!=0)){ ERROR_AT; LIBIS_FAIL(); }
  bigint_check(a);
  bigint_clone(z,a);
  a=bigint_free(a);
}

// z=1/x
/**
 @if en
 @brief Reciprocal `1/x`.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_inv(z, x);
 @endcode
 @see bigint_allocate(), rclone_r(), bigint_check(), bigint_clone(), bigint_free()
 @else
 @brief 逆数 `1/x`。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_inv(z, x);
 @endcode
 @see bigint_allocate(), rclone_r(), bigint_check(), bigint_clone(), bigint_free()
 @endif
 */
void bigint_inv(bigint *z, bigint *x)
{
  bigint *a=NULL;
  a=bigint_allocate();
  rclone_r(BIGINT_NUM(a),BIGINT_DEN(x));
  rclone_r(BIGINT_DEN(a),BIGINT_NUM(x));
  bigint_check(a);  
  bigint_clone(z,a);
  a=bigint_free(a);
}

////////////////////////////////

// z=x+y
/**
 @if en
 @brief Sum `x + y`.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_add(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), radd_mul_rr_exact(), bigint_check(), bigint_clone()
 @else
 @brief 和 `x + y`。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_add(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), radd_mul_rr_exact(), bigint_check(), bigint_clone()
 @endif
 */
void bigint_add(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=bigint_allocate();
  if((e=rmul_rr_exact    (BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=radd_mul_rr_exact(BIGINT_NUM(a),BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rmul_rr_exact    (BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  bigint_check(a);
  bigint_clone(z,a);
  a=bigint_free(a);
}

// z=x-y
/**
 @if en
 @brief Difference `x - y`.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_sub(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), rsub_mul_rr_exact(), bigint_check(), bigint_clone()
 @else
 @brief 差 `x - y`。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_sub(z, x, y);
 @endcode
 @see bigint_allocate(), rmul_rr_exact(), rsub_mul_rr_exact(), bigint_check(), bigint_clone()
 @endif
 */
void bigint_sub(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=bigint_allocate();
  if((e=rmul_rr_exact    (BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rsub_mul_rr_exact(BIGINT_NUM(a),BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rmul_rr_exact    (BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  bigint_check(a);
  bigint_clone(z,a);
  a=bigint_free(a);
}

// z=x^p
/**
 @if en
 @brief Compute x^p.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @param[in] p Input p.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 bigint_pow_n(z, x, p);
 @endcode
 @see bigint_set_one(), bigint_clone(), bigint_allocate_int(), rmul_rr_exact(), bigint_check()
 @else
 @brief x の p 乗。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] p 入力 p。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 bigint_pow_n(z, x, p);
 @endcode
 @see bigint_set_one(), bigint_clone(), bigint_allocate_int(), rmul_rr_exact(), bigint_check()
 @endif
 */
void bigint_pow_n(bigint *z, bigint *x, int p)
{
  int i,e;
  bigint *a=NULL;
  if(p==0){ bigint_set_one(z); return; }
  if(p==1){ bigint_clone(z,x); return; }
  a=bigint_allocate_int(1,1);
  if(p<0){
    for(i=0; i<(-p); i++){
      if((e=rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(a),BIGINT_DEN(x)))!=0){ ERROR_AT; LIBIS_FAIL(); }
      if((e=rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(a),BIGINT_NUM(x)))!=0){ ERROR_AT; LIBIS_FAIL(); }
    }
  }else{
    for(i=0; i<p; i++){
      if((e=rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(a),BIGINT_NUM(x)))!=0){ ERROR_AT; LIBIS_FAIL(); }
      if((e=rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(a),BIGINT_DEN(x)))!=0){ ERROR_AT; LIBIS_FAIL(); }
    }
  }
  bigint_check(a);
  bigint_clone(z,a);
  a=bigint_free(a);
}

/**
 @if en
 @brief Compare rational operands.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Compare rational operands (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Failure path: LIBIS_FAIL. Return expressions include `value`.
 @code{.c}
 int result = bigint_cmp(x, y);
 @endcode
 @see rallocate(), rmul_rr_exact(), cmp_rr(), rmfree()
 @else
 @brief 有理数を比較。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 有理数を比較（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `value`。
 @code{.c}
 int result = bigint_cmp(x, y);
 @endcode
 @see rallocate(), rmul_rr_exact(), cmp_rr(), rmfree()
 @endif
 */
int bigint_cmp(bigint *x, bigint *y)
{
  int value,e;
  rmulti *a=NULL,*b=NULL;
  a=rallocate();
  b=rallocate();
  if((e=rmul_rr_exact(a,BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=rmul_rr_exact(b,BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  value=cmp_rr(a,b);
  a=rmfree(a);
  b=rmfree(b);
  return value;
}

/////////////////////////////////////////////

/**
 @if en
 @brief Test the rational for integer.
 @param[in] x Input x.
 @return Test the rational for integer (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `eq_rd(BIGINT_DEN(x),1)`.
 @code{.c}
 int result = bigint_is_integer(x);
 @endcode
 @see bigint.c
 @else
 @brief 有理数の判定（integer）。
 @param[in] x 入力 x。
 @return 有理数の判定（integer）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `eq_rd(BIGINT_DEN(x),1)`。
 @code{.c}
 int result = bigint_is_integer(x);
 @endcode
 @see bigint.c
 @endif
 */
int bigint_is_integer(bigint *x)
{
  return eq_rd(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Test the rational for nan.
 @param[in] x Input x.
 @return Test the rational for nan (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = bigint_is_nan(x);
 @endcode
 @see ris_nan(), ris_zero(), ris_inf()
 @else
 @brief 有理数の判定（nan）。
 @param[in] x 入力 x。
 @return 有理数の判定（nan）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = bigint_is_nan(x);
 @endcode
 @see ris_nan(), ris_zero(), ris_inf()
 @endif
 */
int bigint_is_nan(bigint *x)
{
  return (ris_nan(BIGINT_NUM(x)) ||
	  ris_nan(BIGINT_DEN(x)) ||
	  (ris_zero(BIGINT_NUM(x)) && ris_zero(BIGINT_DEN(x))) ||
	  (ris_inf(BIGINT_NUM(x)) && ris_inf(BIGINT_DEN(x))));
}

/**
 @if en
 @brief Test the rational for inf.
 @param[in] x Input x.
 @return Test the rational for inf (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = bigint_is_inf(x);
 @endcode
 @see ris_inf(), ris_number(), ris_zero()
 @else
 @brief 有理数の判定（inf）。
 @param[in] x 入力 x。
 @return 有理数の判定（inf）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = bigint_is_inf(x);
 @endcode
 @see ris_inf(), ris_number(), ris_zero()
 @endif
 */
int bigint_is_inf(bigint *x)
{
  return ((ris_inf(BIGINT_NUM(x)) && ris_number(BIGINT_DEN(x))) ||
	  (ris_number(BIGINT_NUM(x)) && ris_zero(BIGINT_DEN(x))));
}

/**
 @if en
 @brief Test the rational for zero.
 @param[in] x Input x.
 @return Test the rational for zero (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `(ris_zero(BIGINT_NUM(x))&&ris_number(BIGINT_DEN(x)))`.
 @code{.c}
 int result = bigint_is_zero(x);
 @endcode
 @see ris_zero(), ris_number()
 @else
 @brief 有理数の判定（zero）。
 @param[in] x 入力 x。
 @return 有理数の判定（zero）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `(ris_zero(BIGINT_NUM(x))&&ris_number(BIGINT_DEN(x)))`。
 @code{.c}
 int result = bigint_is_zero(x);
 @endcode
 @see ris_zero(), ris_number()
 @endif
 */
int bigint_is_zero(bigint *x)
{
  return (ris_zero(BIGINT_NUM(x)) && ris_number(BIGINT_DEN(x)));
}

/**
 @if en
 @brief Test the rational for one.
 @param[in] x Input x.
 @return Test the rational for one (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `eq_rr(BIGINT_NUM(x),BIGINT_DEN(x))`.
 @code{.c}
 int result = bigint_is_one(x);
 @endcode
 @see bigint.c
 @else
 @brief 有理数の判定（one）。
 @param[in] x 入力 x。
 @return 有理数の判定（one）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `eq_rr(BIGINT_NUM(x),BIGINT_DEN(x))`。
 @code{.c}
 int result = bigint_is_one(x);
 @endcode
 @see bigint.c
 @endif
 */
int bigint_is_one(bigint *x)
{
  return eq_rr(BIGINT_NUM(x),BIGINT_DEN(x));
}

/**
 @if en
 @brief Test the rational for neg one.
 @param[in] x Input x.
 @return Test the rational for neg one (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = bigint_is_neg_one(x);
 @endcode
 @see eq_abs_rr(), rget_sgn()
 @else
 @brief 有理数の判定（neg_one）。
 @param[in] x 入力 x。
 @return 有理数の判定（neg_one）（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = bigint_is_neg_one(x);
 @endcode
 @see eq_abs_rr(), rget_sgn()
 @endif
 */
int bigint_is_neg_one(bigint *x)
{
  return (eq_abs_rr(BIGINT_NUM(x),BIGINT_DEN(x)) && (rget_sgn(BIGINT_NUM(x))*rget_sgn(BIGINT_DEN(x)))<0);
}


/////////////////////////////////////////////

/**
 @if en
 @brief Sign of the rational value.
 @param[in] x Input x.
 @return Sign of the rational value (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `rget_sgn(BIGINT_NUM(x))`.
 @code{.c}
 int result = bigint_sgn(x);
 @endcode
 @see bigint.c
 @else
 @brief 有理数の符号。
 @param[in] x 入力 x。
 @return 有理数の符号（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `rget_sgn(BIGINT_NUM(x))`。
 @code{.c}
 int result = bigint_sgn(x);
 @endcode
 @see bigint.c
 @endif
 */
int bigint_sgn(bigint *x)
{
  return rget_sgn(BIGINT_NUM(x));
}

/**
 @if en
 @brief Convert an integer to int, returning zero for non-integers.
 @param[in] x Input x.
 @return Convert an integer to int, returning zero for non-integers (int).
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Return expressions include `(int)rget_i(BIGINT_NUM(x))`, `0`.
 @code{.c}
 int result = bigint_get_si(x);
 @endcode
 @see bigint_is_integer(), rget_i()
 @else
 @brief 整数なら int に変換し、非整数なら 0 を返す。
 @param[in] x 入力 x。
 @return 整数なら int に変換し、非整数なら 0 を返す（int）。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り式の例は `(int)rget_i(BIGINT_NUM(x))`, `0`。
 @code{.c}
 int result = bigint_get_si(x);
 @endcode
 @see bigint_is_integer(), rget_i()
 @endif
 */
int bigint_get_si(bigint *x)
{
  if(bigint_is_integer(x)){
    return (int)rget_i(BIGINT_NUM(x));
  }else{
    return 0;
  }
}

/**
 @if en
 @brief Divide numerator by denominator into a real.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_get_rmulti(z, x);
 @endcode
 @see rdiv_rr()
 @else
 @brief 分子を分母で割って実数に変換。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_get_rmulti(z, x);
 @endcode
 @see rdiv_rr()
 @endif
 */
void bigint_get_rmulti(rmulti *z, bigint *x)
{
  rdiv_rr(z,BIGINT_NUM(x),BIGINT_DEN(x));
}

/**
 @if en
 @brief Convert the rational to a complex number.
 @param[in,out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_get_cmulti(z, x);
 @endcode
 @see cset_r(), cdiv_cr()
 @else
 @brief 有理数を複素数に変換。
 @param[in,out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_get_cmulti(z, x);
 @endcode
 @see cset_r(), cdiv_cr()
 @endif
 */
void bigint_get_cmulti(cmulti *z, bigint *x)
{
  cset_r(z,BIGINT_NUM(x));
  cdiv_cr(z,z,BIGINT_DEN(x));
}

/////////////////////////////////

/**
 @if en
 @brief Display the rational value.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 bigint_print(x);
 @endcode
 @see bigint_is_integer(), mpfr_printf()
 @else
 @brief 有理数を表示。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 bigint_print(x);
 @endcode
 @see bigint_is_integer(), mpfr_printf()
 @endif
 */
void bigint_print(bigint *x)
{
  if(bigint_is_integer(x)){
    mpfr_printf("%.0Rf",BIGINT_NUM(x));
  }else{
    mpfr_printf("%.0Rf/%.0Rf",BIGINT_NUM(x),BIGINT_DEN(x));
  }
}

//EOF
