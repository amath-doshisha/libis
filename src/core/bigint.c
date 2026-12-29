/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<limits.h>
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
 @param[out] x Initialized destination.
 @param[in] value Input value.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_rset_bigint(x, value);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 分子を分母で割った値を格納。
 @param[out] x 初期化済みの格納先。
 @param[in] value 入力 value。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_rset_bigint(x, value);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rset_bigint(rmulti *x, bigint *value)
{
  libis_rdiv_rr(x,BIGINT_NUM(value),BIGINT_DEN(value));
}

////////////////////////////////////////

/**
 @if en
 @brief Allocate numerator and denominator.
 @return Owned rational. Release with libis_bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 bigint * result = libis_bigint_allocate();
 @endcode
 @see libis_rallocate_prec()
 @else
 @brief 分子・分母を確保。
 @return 所有する有理数。libis_bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 bigint * result = libis_bigint_allocate();
 @endcode
 @see libis_rallocate_prec()
 @endif
 */
bigint *libis_bigint_allocate(void)
{
  bigint *x=NULL;
  x=(bigint*)malloc(sizeof(bigint));
  if(!x) LIBIS_FAIL();
  BIGINT_NUM(x)=libis_rallocate_prec(BIGINT_DEFAULT_PREC);
  BIGINT_DEN(x)=libis_rallocate_prec(BIGINT_DEFAULT_PREC);
  return x;
}

/**
 @if en
 @brief Create a rational from integer numerator and denominator.
 @param[in] num Numerator.
 @param[in] den Denominator.
 @return Owned rational. Release with libis_bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 bigint * result = libis_bigint_allocate_int(num, den);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_int()
 @else
 @brief 整数の分子と分母で有理数を生成。
 @param[in] num 分子。
 @param[in] den 分母。
 @return 所有する有理数。libis_bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 bigint * result = libis_bigint_allocate_int(num, den);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_int()
 @endif
 */
bigint *libis_bigint_allocate_int(int num, int den)
{
  bigint *x=NULL;
  x=libis_bigint_allocate();
  libis_bigint_set_int(x,num,den);
  return x;
}

/**
 @if en
 @brief Create a rational from two strings.
 @param[in] num Numerator.
 @param[in] den Denominator.
 @return Owned rational. Release with libis_bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 bigint * result = libis_bigint_allocate_str(num, den);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_str()
 @else
 @brief 二つの文字列から有理数を生成。
 @param[in] num 分子。
 @param[in] den 分母。
 @return 所有する有理数。libis_bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 bigint * result = libis_bigint_allocate_str(num, den);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_str()
 @endif
 */
bigint *libis_bigint_allocate_str(char *num, char *den)
{
  bigint *x=NULL;
  x=libis_bigint_allocate();
  libis_bigint_set_str(x,num,den);
  return x;
}

/**
 @if en
 @brief Parse a rational expression into a new value.
 @param[in] str NUL-terminated text.
 @return Owned rational. Release with libis_bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 bigint * result = libis_bigint_allocate_script(str);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_script()
 @else
 @brief 有理式を読み新規の値を生成。
 @param[in] str NUL 終端文字列。
 @return 所有する有理数。libis_bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 bigint * result = libis_bigint_allocate_script(str);
 @endcode
 @see libis_bigint_allocate(), libis_bigint_set_script()
 @endif
 */
bigint *libis_bigint_allocate_script(char *str)
{
  bigint *x=NULL;
  x=libis_bigint_allocate();
  libis_bigint_set_script(x,str);
  return x;
}

// y=x
/**
 @if en
 @brief Allocate a copy of x.
 @param[in] x Input x.
 @return Owned rational. Release with libis_bigint_free().
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 bigint * result = libis_bigint_allocate_clone(x);
 @endcode
 @see libis_rallocate_clone()
 @else
 @brief x の複製を確保。
 @param[in] x 入力 x。
 @return 所有する有理数。libis_bigint_free() で解放する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 bigint * result = libis_bigint_allocate_clone(x);
 @endcode
 @see libis_rallocate_clone()
 @endif
 */
bigint *libis_bigint_allocate_clone(bigint *x)
{
  bigint *y=NULL;
  y=(bigint*)malloc(sizeof(bigint));
  if(!y) LIBIS_FAIL();
  BIGINT_NUM(y)=libis_rallocate_clone(BIGINT_NUM(x));
  BIGINT_DEN(y)=libis_rallocate_clone(BIGINT_DEN(x));
  return y;
}

/**
 @if en
 @brief Normalize the rational, handling exceptional numerator and denominator values.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_normalize(x);
 @endcode
 @see libis_ris_nan(), libis_bigint_set_nan(), libis_ris_zero(), libis_bigint_set_inf(), libis_bigint_set_zero()
 @else
 @brief 分子と分母の特殊値を処理して有理数を正規化。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_normalize(x);
 @endcode
 @see libis_ris_nan(), libis_bigint_set_nan(), libis_ris_zero(), libis_bigint_set_inf(), libis_bigint_set_zero()
 @endif
 */
void libis_bigint_normalize(bigint *x)
{
  int s=1,e;
  rmulti *gcd=NULL;
  if(libis_bigint_is_nan(x)){ libis_bigint_set_nan(x); return; }
  if(libis_ris_inf(BIGINT_DEN(x))){ libis_bigint_set_zero(x); return; }
  if(libis_ris_inf(BIGINT_NUM(x))){
    if(libis_ris_negative(BIGINT_DEN(x))) libis_rneg_r(BIGINT_NUM(x),BIGINT_NUM(x));
    libis_bigint_set_inf(x);
    return;
  }
  if(libis_ris_zero(BIGINT_DEN(x)))                            { libis_bigint_set_inf(x);  return; }
  else if(libis_ris_zero(BIGINT_NUM(x)))                            { libis_bigint_set_zero(x); return; }
  else if(libis_eq_rr(BIGINT_NUM(x),BIGINT_DEN(x)))                   { libis_bigint_set_one(x);  return; }
  // check sgn
  if(libis_rget_sgn(BIGINT_NUM(x))<0)                               { s*=-1; libis_rneg_r(BIGINT_NUM(x),BIGINT_NUM(x)); }
  if(libis_rget_sgn(BIGINT_DEN(x))<0)                               { s*=-1; libis_rneg_r(BIGINT_DEN(x),BIGINT_DEN(x)); }
  // check common factors
  gcd=libis_rallocate_prec(MAX2(libis_rget_prec(BIGINT_NUM(x)),libis_rget_prec(BIGINT_DEN(x))));
  libis_rgcd_rr(gcd,BIGINT_NUM(x),BIGINT_DEN(x));
  if(!libis_ris_zero(gcd) && !libis_eq_rd(gcd,1)){
    if((e=libis_rdiv_rr_rounding_check(BIGINT_NUM(x),BIGINT_NUM(x),gcd))!=0){ ERROR_AT; LIBIS_FAIL(); }
    if((e=libis_rdiv_rr_rounding_check(BIGINT_DEN(x),BIGINT_DEN(x),gcd))!=0){ ERROR_AT; LIBIS_FAIL(); }
  }
  // set sgn
  if(s<0){ libis_rneg_r(BIGINT_NUM(x),BIGINT_NUM(x)); }
  // done
  gcd=libis_rmfree(gcd);
}

/**
 @if en
 @brief Nonnegative greatest common divisor. gcd(m,0) = |m|. Nonfinite inputs give NaN.
 @param[out] gcd Initialized destination.
 @param[in] m0 First operand.
 @param[in] n0 Second operand.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_rgcd_rr(gcd, m0, n0);
 @endcode
 @see libis_ris_zero(), libis_rset_i(), libis_eq_rd(), libis_lt_rr(), libis_eq_rr()
 @else
 @brief 非負の最大公約数を求める。gcd(m,0) は |m|、非有限の入力には NaN を返す。
 @param[out] gcd 初期化済みの格納先。
 @param[in] m0 第 1 被演算数。
 @param[in] n0 第 2 被演算数。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_rgcd_rr(gcd, m0, n0);
 @endcode
 @see libis_ris_zero(), libis_rset_i(), libis_eq_rd(), libis_lt_rr(), libis_eq_rr()
 @endif
 */
void libis_rgcd_rr(rmulti *gcd, rmulti *m0, rmulti *n0)
{
  int prec=MAX2(libis_rget_prec(m0),libis_rget_prec(n0));
  rmulti *m,*n;
  if(!mpfr_number_p(m0) || !mpfr_number_p(n0)){ libis_rset_nan(gcd); return; }
  m=libis_rallocate_prec(prec);
  n=libis_rallocate_prec(prec);
  mpfr_abs(m,m0,MPFR_RNDN);
  mpfr_abs(n,n0,MPFR_RNDN);
  while(!mpfr_zero_p(n)){
    mpfr_fmod(m,m,n,MPFR_RNDN);
    mpfr_swap(m,n);
  }
  libis_rclone_r(gcd,m);
  libis_rmfree(m);
  libis_rmfree(n);
}

/**
 @if en
 @brief Release numerator, denominator and container.
 @param[in] x Input x.
 @return NULL.
 @details All aliases become invalid.
 @code{.c}
 bigint * result = libis_bigint_free(x);
 @endcode
 @see libis_rmfree()
 @else
 @brief 分子・分母と本体を解放。
 @param[in] x 入力 x。
 @return NULL。
 @details 別名参照も無効になる。
 @code{.c}
 bigint * result = libis_bigint_free(x);
 @endcode
 @see libis_rmfree()
 @endif
 */
bigint *libis_bigint_free(bigint *x)
{
  if(x==NULL){ return NULL; }
  BIGINT_NUM(x)=libis_rmfree(BIGINT_NUM(x));
  BIGINT_DEN(x)=libis_rmfree(BIGINT_DEN(x));
  free(x);
  x=NULL;
  return x;
}

////////////////////////////////////////////

/**
 @if en
 @brief Assign NaN.
 @param[out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_nan(x);
 @endcode
 @see libis_rset_nan(), libis_rset_i()
 @else
 @brief NaN の設定。
 @param[out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_nan(x);
 @endcode
 @see libis_rset_nan(), libis_rset_i()
 @endif
 */
void libis_bigint_set_nan(bigint *x)
{
  libis_rset_nan(BIGINT_NUM(x));
  libis_rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Set the numerator to infinity using its current sign and the denominator to one.
 @param[in,out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_inf(x);
 @endcode
 @see libis_rset_inf(), libis_rget_sgn(), libis_rset_i()
 @else
 @brief 現在の分子の符号を使って分子を無限大にし、分母を 1 にする。
 @param[in,out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_inf(x);
 @endcode
 @see libis_rset_inf(), libis_rget_sgn(), libis_rset_i()
 @endif
 */
void libis_bigint_set_inf(bigint *x)
{
  libis_rset_inf(BIGINT_NUM(x),libis_rget_sgn(BIGINT_NUM(x)));
  libis_rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Assign zero.
 @param[out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_zero(x);
 @endcode
 @see libis_rset_i()
 @else
 @brief ゼロの設定。
 @param[out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_zero(x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_bigint_set_zero(bigint *x)
{
  libis_rset_i(BIGINT_NUM(x),0);
  libis_rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Assign one.
 @param[out] x Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_one(x);
 @endcode
 @see libis_rset_i()
 @else
 @brief 1 の設定。
 @param[out] x 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_one(x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_bigint_set_one(bigint *x)
{
  libis_rset_i(BIGINT_NUM(x),1);
  libis_rset_i(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Set x to num/den and normalize.
 @param[out] x Initialized destination.
 @param[in] num Numerator.
 @param[in] den Denominator.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_int(x, num, den);
 @endcode
 @see libis_rset_i(), libis_bigint_normalize()
 @else
 @brief x に num/den を設定し正規化。
 @param[out] x 初期化済みの格納先。
 @param[in] num 分子。
 @param[in] den 分母。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_int(x, num, den);
 @endcode
 @see libis_rset_i(), libis_bigint_normalize()
 @endif
 */
void libis_bigint_set_int(bigint *x, int num, int den)
{
  libis_rset_i(BIGINT_NUM(x),num);
  libis_rset_i(BIGINT_DEN(x),den);
  libis_bigint_normalize(x);
}

/**
 @if en
 @brief Read numerator and denominator from strings.
 @param[out] x Initialized destination.
 @param[in] num Numerator.
 @param[in] den Denominator.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_set_str(x, num, den);
 @endcode
 @see libis_rround(), libis_rset_s(), libis_bigint_normalize()
 @else
 @brief 文字列から分子と分母を取得。
 @param[out] x 初期化済みの格納先。
 @param[in] num 分子。
 @param[in] den 分母。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_set_str(x, num, den);
 @endcode
 @see libis_rround(), libis_rset_s(), libis_bigint_normalize()
 @endif
 */
void libis_bigint_set_str(bigint *x, char *num, char *den)
{
  int p_num,p_den;
  if(strlen(num)>(INT_MAX-BIGINT_DEFAULT_PREC)/4 || strlen(den)>(INT_MAX-BIGINT_DEFAULT_PREC)/4) LIBIS_FAIL();
  p_num=(((int)(((int)strlen(num))/(log10(2.0))))/BIGINT_DEFAULT_PREC+1)*BIGINT_DEFAULT_PREC;
  p_den=(((int)(((int)strlen(den))/(log10(2.0))))/BIGINT_DEFAULT_PREC+1)*BIGINT_DEFAULT_PREC;
  libis_rround(BIGINT_NUM(x),p_num);
  libis_rround(BIGINT_DEN(x),p_den);
  libis_rset_s(BIGINT_NUM(x),num);
  libis_rset_s(BIGINT_DEN(x),den);
  libis_bigint_normalize(x);
}

/**
 @if en
 @brief Read a numerator and an optional slash followed by a denominator. The default denominator is one.
 @param[out] x Initialized destination.
 @param[in] str NUL-terminated text.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_set_script(x, str);
 @endcode
 @see libis_strings_split(), libis_bigint_set_str(), libis_strings_del()
 @else
 @brief 分子と、区切り文字 / に続く分母を読み取る。分母を省くと 1 とする。
 @param[out] x 初期化済みの格納先。
 @param[in] str NUL 終端文字列。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_set_script(x, str);
 @endcode
 @see libis_strings_split(), libis_bigint_set_str(), libis_strings_del()
 @endif
 */
void libis_bigint_set_script(bigint *x, char *str)
{
  strings *list=NULL;
  list=libis_strings_split(str,"/",NULL,NULL," \t\n");
  if(list!=NULL && list->n==1){
    libis_bigint_set_str(x,list->str[0],"1");
  }else if(list!=NULL && list->n==2){
    libis_bigint_set_str(x,list->str[0],list->str[1]);
  }else{
    printf("Error in void libis_bigint_set_script(bigint *x, char *str)\n");
    printf("str=%s",str);
    LIBIS_FAIL();
  }
  list=libis_strings_del(list);
}


/**
 @if en
 @brief Convert a rational to a real interval.
 @param[out] z0 Lower endpoint, rounded downward.
 @param[out] z1 Upper endpoint, rounded upward.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_irset_bigint(z0, z1, x);
 @endcode
 @see mpfr_div()
 @else
 @brief 有理数を実区間に変換。
 @param[out] z0 下向きに丸めた下端。
 @param[out] z1 上向きに丸めた上端。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_irset_bigint(z0, z1, x);
 @endcode
 @see mpfr_div()
 @endif
 */
void libis_irset_bigint(rmulti *z0, rmulti *z1, bigint *x)
{
  mpfr_div(z0,BIGINT_NUM(x),BIGINT_DEN(x),MPFR_RNDD); // lower bound
  mpfr_div(z1,BIGINT_NUM(x),BIGINT_DEN(x),MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Convert a rational to a complex interval.
 @param[out] z0 Lower endpoint, rounded downward.
 @param[out] z1 Upper endpoint, rounded upward.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_icset_bigint(z0, z1, x);
 @endcode
 @see libis_irset_bigint(), libis_irset_d()
 @else
 @brief 有理数を複素区間に変換。
 @param[out] z0 下向きに丸めた下端。
 @param[out] z1 上向きに丸めた上端。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_icset_bigint(z0, z1, x);
 @endcode
 @see libis_irset_bigint(), libis_irset_d()
 @endif
 */
void libis_icset_bigint(cmulti *z0, cmulti *z1, bigint *x)
{
  libis_irset_bigint(C_R(z0),C_R(z1),x);
  libis_irset_d(C_I(z0),C_I(z1),0,0);
}


///////////////////////////////////////////////////////

// y=x
/**
 @if en
 @brief Copy value and precision.
 @param[out] y Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_clone(y, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 値と精度の複製。
 @param[out] y 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_clone(y, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_bigint_clone(bigint *y, bigint *x)
{
  libis_rclone_r(BIGINT_NUM(y),BIGINT_NUM(x));
  libis_rclone_r(BIGINT_DEN(y),BIGINT_DEN(x));
}

// x<->y
/**
 @if en
 @brief Exchange operands.
 @param[in,out] x Initialized destination.
 @param[in,out] y Initialized destination.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_swap(x, y);
 @endcode
 @see libis_rswap()
 @else
 @brief 値の交換。
 @param[in,out] x 初期化済みの格納先。
 @param[in,out] y 初期化済みの格納先。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_swap(x, y);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_bigint_swap(bigint *x, bigint *y)
{
  libis_rswap(BIGINT_NUM(x),BIGINT_NUM(y));
  libis_rswap(BIGINT_DEN(x),BIGINT_DEN(y));
}

///////////////////////////////////////

// y=-x
/**
 @if en
 @brief Negate `-x`.
 @param[out] y Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_neg(y, x);
 @endcode
 @see libis_bigint_clone(), libis_rneg_r(), libis_bigint_normalize()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_neg(y, x);
 @endcode
 @see libis_bigint_clone(), libis_rneg_r(), libis_bigint_normalize()
 @endif
 */
void libis_bigint_neg(bigint *y, bigint *x)
{
  libis_bigint_clone(y,x);
  libis_rneg_r(BIGINT_NUM(y),BIGINT_NUM(y));
  libis_bigint_normalize(y);
}

// z=x*y
/**
 @if en
 @brief Product `x * y`.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_mul(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @else
 @brief 積 `x * y`。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_mul(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @endif
 */
void libis_bigint_mul(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=libis_bigint_allocate();
  if((e=libis_rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  libis_bigint_normalize(a);
  libis_bigint_clone(z,a);
  a=libis_bigint_free(a);
}

// z=x/y
/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_div(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @else
 @brief 商 `x / y`。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_div(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @endif
 */
void libis_bigint_div(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=libis_bigint_allocate();
  if((e=libis_rmul_rr_exact(BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y))!=0)){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rmul_rr_exact(BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_NUM(y))!=0)){ ERROR_AT; LIBIS_FAIL(); }
  libis_bigint_normalize(a);
  libis_bigint_clone(z,a);
  a=libis_bigint_free(a);
}

// z=1/x
/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_inv(z, x);
 @endcode
 @see libis_bigint_allocate(), libis_rclone_r(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_inv(z, x);
 @endcode
 @see libis_bigint_allocate(), libis_rclone_r(), libis_bigint_normalize(), libis_bigint_clone(), libis_bigint_free()
 @endif
 */
void libis_bigint_inv(bigint *z, bigint *x)
{
  bigint *a=NULL;
  a=libis_bigint_allocate();
  libis_rclone_r(BIGINT_NUM(a),BIGINT_DEN(x));
  libis_rclone_r(BIGINT_DEN(a),BIGINT_NUM(x));
  libis_bigint_normalize(a);
  libis_bigint_clone(z,a);
  a=libis_bigint_free(a);
}

////////////////////////////////

// z=x+y
/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_add(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_radd_mul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone()
 @else
 @brief 和 `x + y`。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_add(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_radd_mul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone()
 @endif
 */
void libis_bigint_add(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=libis_bigint_allocate();
  if((e=libis_rmul_rr_exact    (BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_radd_mul_rr_exact(BIGINT_NUM(a),BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rmul_rr_exact    (BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  libis_bigint_normalize(a);
  libis_bigint_clone(z,a);
  a=libis_bigint_free(a);
}

// z=x-y
/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @param[in] y Input y.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_sub(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_rsub_mul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone()
 @else
 @brief 差 `x - y`。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_sub(z, x, y);
 @endcode
 @see libis_bigint_allocate(), libis_rmul_rr_exact(), libis_rsub_mul_rr_exact(), libis_bigint_normalize(), libis_bigint_clone()
 @endif
 */
void libis_bigint_sub(bigint *z, bigint *x, bigint *y)
{
  int e;
  bigint *a=NULL;
  a=libis_bigint_allocate();
  if((e=libis_rmul_rr_exact    (BIGINT_NUM(a),BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rsub_mul_rr_exact(BIGINT_NUM(a),BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rmul_rr_exact    (BIGINT_DEN(a),BIGINT_DEN(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  libis_bigint_normalize(a);
  libis_bigint_clone(z,a);
  a=libis_bigint_free(a);
}

// z=x^p
/**
 @if en
 @brief Compute x^p.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @param[in] p Signed exponent.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_bigint_pow_n(z, x, p);
 @endcode
 @see libis_bigint_set_one(), libis_bigint_clone(), libis_bigint_allocate_int(), libis_rmul_rr_exact(), libis_bigint_normalize()
 @else
 @brief x の p 乗。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @param[in] p 符号付き整数指数。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_bigint_pow_n(z, x, p);
 @endcode
 @see libis_bigint_set_one(), libis_bigint_clone(), libis_bigint_allocate_int(), libis_rmul_rr_exact(), libis_bigint_normalize()
 @endif
 */
void libis_bigint_pow_n(bigint *z, bigint *x, int p)
{
  unsigned int e=p<0 ? 0u-(unsigned int)p : (unsigned int)p;
  bigint *a,*base;
  if(!e){ libis_bigint_set_one(z); return; }
  a=libis_bigint_allocate_int(1,1);
  base=libis_bigint_allocate_clone(x);
  if(p<0) libis_bigint_inv(base,x);
  while(e){
    if(e&1u) libis_bigint_mul(a,a,base);
    e>>=1;
    if(e) libis_bigint_mul(base,base,base);
  }
  libis_bigint_clone(z,a);
  libis_bigint_free(base);
  libis_bigint_free(a);
}

/**
 @if en
 @brief Compare rational operands.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Negative, zero or positive according to the comparison of cross products. Use normalized inputs.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_bigint_cmp(x, y);
 @endcode
 @see libis_rallocate(), libis_rmul_rr_exact(), libis_cmp_rr(), libis_rmfree()
 @else
 @brief 有理数を比較。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 正規化済みの入力について分子と相手の分母の積を比較し、負、0、正を返す。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_bigint_cmp(x, y);
 @endcode
 @see libis_rallocate(), libis_rmul_rr_exact(), libis_cmp_rr(), libis_rmfree()
 @endif
 */
int libis_bigint_cmp(bigint *x, bigint *y)
{
  int value,e;
  rmulti *a=NULL,*b=NULL;
  a=libis_rallocate();
  b=libis_rallocate();
  if((e=libis_rmul_rr_exact(a,BIGINT_NUM(x),BIGINT_DEN(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  if((e=libis_rmul_rr_exact(b,BIGINT_DEN(x),BIGINT_NUM(y)))!=0){ ERROR_AT; LIBIS_FAIL(); }
  value=libis_cmp_rr(a,b);
  a=libis_rmfree(a);
  b=libis_rmfree(b);
  return value;
}

/////////////////////////////////////////////

/**
 @if en
 @brief Test for an integer numerator with denominator one.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_integer(x);
 @endcode
 @see bigint.c
 @else
 @brief 分子が整数で分母が 1 かを判定する。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_integer(x);
 @endcode
 @see bigint.c
 @endif
 */
int libis_bigint_is_integer(bigint *x)
{
  return mpfr_integer_p(BIGINT_NUM(x)) && libis_eq_rd(BIGINT_DEN(x),1);
}

/**
 @if en
 @brief Test for NaN in either component, zero over zero, or infinity over infinity.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_nan(x);
 @endcode
 @see libis_ris_nan(), libis_ris_zero(), libis_ris_inf()
 @else
 @brief 分子か分母が NaN、両方が 0、または両方が無限大かを判定する。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_nan(x);
 @endcode
 @see libis_ris_nan(), libis_ris_zero(), libis_ris_inf()
 @endif
 */
int libis_bigint_is_nan(bigint *x)
{
  return (libis_ris_nan(BIGINT_NUM(x)) ||
	  libis_ris_nan(BIGINT_DEN(x)) ||
	  (libis_ris_zero(BIGINT_NUM(x)) && libis_ris_zero(BIGINT_DEN(x))) ||
	  (libis_ris_inf(BIGINT_NUM(x)) && libis_ris_inf(BIGINT_DEN(x))));
}

/**
 @if en
 @brief Test for infinity. Exclude indeterminate pairs such as zero over zero.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_inf(x);
 @endcode
 @see libis_ris_inf(), libis_ris_number(), libis_ris_zero()
 @else
 @brief 無限大かを判定する。0/0 などの不定形は除く。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_inf(x);
 @endcode
 @see libis_ris_inf(), libis_ris_number(), libis_ris_zero()
 @endif
 */
int libis_bigint_is_inf(bigint *x)
{
  if(libis_bigint_is_nan(x)) return 0;
  return libis_ris_inf(BIGINT_NUM(x)) || libis_ris_zero(BIGINT_DEN(x));
}

/**
 @if en
 @brief Test for zero, including a finite numerator over an infinite denominator. Exclude indeterminate pairs.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_zero(x);
 @endcode
 @see libis_ris_zero(), libis_ris_number()
 @else
 @brief 不定形を除き、値がゼロかを判定する。有限値を無限大で割った場合も含む。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_zero(x);
 @endcode
 @see libis_ris_zero(), libis_ris_number()
 @endif
 */
int libis_bigint_is_zero(bigint *x)
{
  if(libis_bigint_is_nan(x)) return 0;
  return libis_ris_zero(BIGINT_NUM(x)) || libis_ris_inf(BIGINT_DEN(x));
}

/**
 @if en
 @brief Test for a value of one. Exclude indeterminate pairs.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_one(x);
 @endcode
 @see bigint.c
 @else
 @brief 不定形を除き、値が 1 かを判定する。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_one(x);
 @endcode
 @see bigint.c
 @endif
 */
int libis_bigint_is_one(bigint *x)
{
  if(libis_bigint_is_nan(x)) return 0;
  return libis_eq_rr(BIGINT_NUM(x),BIGINT_DEN(x));
}

/**
 @if en
 @brief Test for a value of minus one. Exclude indeterminate pairs.
 @param[in] x Input x.
 @return Nonzero if the test succeeds, zero otherwise.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_is_neg_one(x);
 @endcode
 @see libis_eq_abs_rr(), libis_rget_sgn()
 @else
 @brief 不定形を除き、値が −1 かを判定する。
 @param[in] x 入力 x。
 @return 条件を満たせば非ゼロ、それ以外は 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_is_neg_one(x);
 @endcode
 @see libis_eq_abs_rr(), libis_rget_sgn()
 @endif
 */
int libis_bigint_is_neg_one(bigint *x)
{
  if(libis_bigint_is_nan(x)) return 0;
  return libis_eq_abs_rr(BIGINT_NUM(x),BIGINT_DEN(x)) &&
         libis_rget_sgn(BIGINT_NUM(x))*libis_rget_sgn(BIGINT_DEN(x))<0;
}


/////////////////////////////////////////////

/**
 @if en
 @brief Sign of the rational value.
 @param[in] x Input x.
 @return Sign of the numerator. Normalize the denominator before use.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_sgn(x);
 @endcode
 @see bigint.c
 @else
 @brief 有理数の符号。
 @param[in] x 入力 x。
 @return 分子の符号。使用前に分母の符号を正規化する。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_sgn(x);
 @endcode
 @see bigint.c
 @endif
 */
int libis_bigint_sgn(bigint *x)
{
  return libis_rget_sgn(BIGINT_NUM(x));
}

/**
 @if en
 @brief Convert an integer to int, returning zero for non-integers.
 @param[in] x Input x.
 @return Integer clamped to the int range, or zero if libis_bigint_is_integer() is false.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision.
 @code{.c}
 int result = libis_bigint_get_si(x);
 @endcode
 @see libis_bigint_is_integer(), libis_rget_i()
 @else
 @brief 整数なら int に変換し、非整数なら 0 を返す。
 @param[in] x 入力 x。
 @return int の範囲に制限した整数。libis_bigint_is_integer() が偽なら 0。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。
 @code{.c}
 int result = libis_bigint_get_si(x);
 @endcode
 @see libis_bigint_is_integer(), libis_rget_i()
 @endif
 */
int libis_bigint_get_si(bigint *x)
{
  if(libis_bigint_is_integer(x)){
    return (int)libis_rget_i(BIGINT_NUM(x));
  }else{
    return 0;
  }
}

/**
 @if en
 @brief Divide numerator by denominator into a real.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_get_rmulti(z, x);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 分子を分母で割って実数に変換。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_get_rmulti(z, x);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_bigint_get_rmulti(rmulti *z, bigint *x)
{
  libis_rdiv_rr(z,BIGINT_NUM(x),BIGINT_DEN(x));
}

/**
 @if en
 @brief Convert the rational to a complex number.
 @param[out] z Initialized destination.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_get_cmulti(z, x);
 @endcode
 @see libis_rdiv_rr(), libis_rset_zero()
 @else
 @brief 有理数を複素数に変換。
 @param[out] z 初期化済みの格納先。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_get_cmulti(z, x);
 @endcode
 @see libis_rdiv_rr(), libis_rset_zero()
 @endif
 */
void libis_bigint_get_cmulti(cmulti *z, bigint *x)
{
  libis_rdiv_rr(C_R(z),BIGINT_NUM(x),BIGINT_DEN(x));
  libis_rset_zero(C_I(z));
}

/////////////////////////////////

/**
 @if en
 @brief Write the integer or numerator/denominator to stdout without a newline.
 @param[in] x Input x.
 @details The numerator and denominator are multiprecision reals. Use separate initialized storage. Rational normalization and conversion may change precision. No return value.
 @code{.c}
 libis_bigint_print(x);
 @endcode
 @see libis_bigint_is_integer(), mpfr_printf()
 @else
 @brief 整数または分子/分母を改行なしで標準出力に書き出す。
 @param[in] x 入力 x。
 @details 分子・分母は多倍長実数。初期化した別領域を使う。正規化や変換で精度が変わり得る。 戻り値なし。
 @code{.c}
 libis_bigint_print(x);
 @endcode
 @see libis_bigint_is_integer(), mpfr_printf()
 @endif
 */
void libis_bigint_print(bigint *x)
{
  if(libis_bigint_is_integer(x)){
    mpfr_printf("%.0Rf",BIGINT_NUM(x));
  }else{
    mpfr_printf("%.0Rf/%.0Rf",BIGINT_NUM(x),BIGINT_DEN(x));
  }
}

//EOF
