/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_func.h"

/**
 @file  irmulti.c
 @brief 多倍長精度実数型rmultiの機械区間演算に関する関数の定義.
 @details ベクトルに関しては @ref irvec.c を参照のこと.
          行列に関しては @ref irmat.c を参照のこと.
 */


#define RA(X,P) ((X)=rallocate_prec(P))
#define CA(X,P) ((X)=callocate_prec(P))
#define RF(X) ((X)=rmfree(X))
#define CF(X) ((X)=cmfree(X))
#define RAr(X,P) ((X)=rallocate_prec(rget_prec(P)))
#define CAr(X,P) ((X)=callocate_prec(rget_prec(P)))


/** @name irmulti型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irset_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_set()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irset_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_set()
 @endif
 */
void irset_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_set(y0,x0,MPFR_RNDD); // lower bound
  mpfr_set(y1,x1,MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irset_dr(y0, y1, x0, x1);
 @endcode
 @see mpfr_set_d(), mpfr_set()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irset_dr(y0, y1, x0, x1);
 @endcode
 @see mpfr_set_d(), mpfr_set()
 @endif
 */
void irset_dr(rmulti *y0, rmulti *y1, double x0, rmulti *x1)
{
  mpfr_set_d(y0,x0,MPFR_RNDD); // lower bound
  mpfr_set  (y1,x1,MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irset_rd(y0, y1, x0, x1);
 @endcode
 @see mpfr_set(), mpfr_set_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irset_rd(y0, y1, x0, x1);
 @endcode
 @see mpfr_set(), mpfr_set_d()
 @endif
 */
void irset_rd(rmulti *y0, rmulti *y1, rmulti *x0, double x1)
{
  mpfr_set  (y0,x0,MPFR_RNDD); // lower bound
  mpfr_set_d(y1,x1,MPFR_RNDU); // uppper bound
}

/**
 @if en
 @brief Enclose two double endpoints at the respective output precisions.
 @param[out] y0 Lower endpoint rounded down.
 @param[out] y1 Distinct upper endpoint rounded up.
 @param[in] x0 Lower double.
 @param[in] x1 Upper double, at least x0. Ordering is not checked.
 Both destinations must be initialized and remain caller-owned. No return value.
 @see MPFR mpfr_set_d and samples/c/interval.c.
 @else
 @brief 倍精度実数の設定 [y0,y1]=[x0,x1].
 @param[out] y0 下向き丸めの下限。
 @param[out] y1 上向き丸めの上限。y0 とは別領域。
 @param[in] x0 入力下限。
 @param[in] x1 入力上限。大小関係は検査しない。
 呼出側で初期化した各出力の精度を使う。戻り値なし。MPFR の mpfr_set_d と samples/c/interval.c 参照。
 @endif
 */
void irset_d(rmulti *y0, rmulti *y1, double x0, double x1)
{
  mpfr_set_d(y0,x0,MPFR_RNDD); // lower bound
  mpfr_set_d(y1,x1,MPFR_RNDU); // upper bound
}


/**
 @if en
 @brief Parse numeric text.
 @param[out] x0 Lower endpoint.
 @param[out] x1 Upper endpoint.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irset_s(x0, x1, s);
 @endcode
 @see rget_prec(), callocate_prec(), icset_s(), irset_r()
 @else
 @brief 数値文字列の変換。
 @param[out] x0 下端。
 @param[out] x1 上端。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irset_s(x0, x1, s);
 @endcode
 @see rget_prec(), callocate_prec(), icset_s(), irset_r()
 @endif
 */
void irset_s(rmulti *x0, rmulti *x1, char *s)
{
  int p0,p1,prec;
  cmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(x0); p1=rget_prec(x1); prec=MAX2(p0,p1);
  a0=callocate_prec(prec);
  a1=callocate_prec(prec);  
  icset_s(a0,a1,s);
  irset_r(x0,x1,C_R(a0),C_R(a1));
}


/**
 @if en
 @brief Round toward negative infinity.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irintfloor_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_floor()
 @else
 @brief 負の無限大方向への整数化。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irintfloor_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_floor()
 @endif
 */
void irintfloor_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_floor(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_floor(y1,x1,MPFR_RNDU);  // uppper bound
}

/**
 @if en
 @brief Round toward positive infinity.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irintceil_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_ceil()
 @else
 @brief 正の無限大方向への整数化。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irintceil_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_ceil()
 @endif
 */
void irintceil_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_ceil(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_ceil(y1,x1,MPFR_RNDU);  // uppper bound
}


/**
 @if en
 @brief Round to an integer.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irintround_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_round()
 @else
 @brief 整数への丸め。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irintround_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_round()
 @endif
 */
void irintround_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_round(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_round(y1,x1,MPFR_RNDU);  // uppper bound
}

/**
 @if en
 @brief Truncate toward zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irinttrunc_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_trunc()
 @else
 @brief ゼロ方向への整数化。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irinttrunc_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_trunc()
 @endif
 */
void irinttrunc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_trunc(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_trunc(y1,x1,MPFR_RNDU);  // uppper bound
}

/**
 @if en
 @brief Decimal digit adjustment.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irtrunc10_r(y0, y1, x0, x1, digits);
 @endcode
 @see rget_prec(), irmid_r(), rabs_r(), rlog10_r(), rfloor_r()
 @else
 @brief 十進桁数の調整。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irtrunc10_r(y0, y1, x0, x1, digits);
 @endcode
 @see rget_prec(), irmid_r(), rabs_r(), rlog10_r(), rfloor_r()
 @endif
 */
void irtrunc10_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits)
{
  int p0,p1,prec;
  rmulti *mid=NULL,*a=NULL;
  /* A zero component has no digit scale and is already exact. */
  if(mpfr_zero_p(x0) && mpfr_zero_p(x1)){ irset_r(y0,y1,x0,x1); return; }
  p0=rget_prec(y0); p1=rget_prec(y1); prec=MAX2(p0,p1);
  RA(mid,prec); RA(a,prec);
  // a=10^(floor(log10(abs(x)))-(digits-1))
  irmid_r(mid,x0,x1);
  rabs_r(a,mid); rlog10_r(a,a); rfloor_r(a,a); rsub_rd(a,a,digits-1); rexp10_r(a,a);
  // y=fix(x/a)*a
  irdiv_rr(y0,y1,x0,x1,a,a); irinttrunc_r(y0,y1,y0,y1); irmul_rr(y0,y1,y0,y1,a,a);
  RF(mid); RF(a);
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irtrunc2_r(y0, y1, x0, x1, digits);
 @endcode
 @see rget_prec(), irmid_r(), rabs_r(), rlog2_r(), rfloor_r()
 @else
 @brief 二進桁数の調整。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irtrunc2_r(y0, y1, x0, x1, digits);
 @endcode
 @see rget_prec(), irmid_r(), rabs_r(), rlog2_r(), rfloor_r()
 @endif
 */
void irtrunc2_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits)
{
  int p0,p1,prec;
  rmulti *mid=NULL,*a=NULL;
  /* A zero component has no digit scale and is already exact. */
  if(mpfr_zero_p(x0) && mpfr_zero_p(x1)){ irset_r(y0,y1,x0,x1); return; }
  p0=rget_prec(y0); p1=rget_prec(y1); prec=MAX2(p0,p1);
  RA(mid,prec); RA(a,prec);
  // a=2^(floor(log2(abs(x)))-(digits-1))
  irmid_r(mid,x0,x1);
  rabs_r(a,mid); rlog2_r(a,a); rfloor_r(a,a); rsub_rd(a,a,digits-1); rexp2_r(a,a);
  // y=fix(x/a)*a
  irdiv_rr(y0,y1,x0,x1,a,a); irinttrunc_r(y0,y1,y0,y1); irmul_rr(y0,y1,y0,y1,a,a);
  RF(mid); RF(a);
}

/** @} */
/** @name irmulti型の型変換に関する関数 */
/** @{ */

/** @} */
/** @name irmulti型の１入力の数学演算子 */
/** @{ */

/**
 @if en
 @brief Maximum component precision in bits.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Maximum component precision in bits (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = irget_prec(x0, x1);
 @endcode
 @see rget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = irget_prec(x0, x1);
 @endcode
 @see rget_prec()
 @endif
 */
int irget_prec(rmulti *x0, rmulti *x1)
{
  int p0,p1;
  p0=rget_prec(x0);
  p1=rget_prec(x1);
  return MAX2(p0,p1);
}

/**
 @if en
 @brief Sign of the midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Sign of the midpoint (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = irget_sgn(x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irmid_r(), rget_sgn()
 @else
 @brief 中点の符号。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = irget_sgn(x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irmid_r(), rget_sgn()
 @endif
 */
int irget_sgn(rmulti *x0, rmulti *x1)
{
  int value;
  rmulti *mid=NULL;
  mid=rallocate_prec(MAX2(rget_prec(x0),rget_prec(x1)));
  irmid_r(mid,x0,x1);
  value=rget_sgn(mid);
  RF(mid);
  return value;
}

/**
 @if en
 @brief Binary exponent of the midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Binary exponent of the midpoint (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @note Return zero for a zero or nonfinite midpoint.
 @code{.c}
 int result = irget_exp(x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irmid_r(), rget_exp()
 @else
 @brief 中点の二進指数。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @note 中点がゼロまたは非有限値なら 0 を返す。
 @code{.c}
 int result = irget_exp(x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irmid_r(), rget_exp()
 @endif
 */
int irget_exp(rmulti *x0, rmulti *x1)
{
  int value;
  rmulti *mid=NULL;
  mid=rallocate_prec(MAX2(rget_prec(x0),rget_prec(x1)));
  irmid_r(mid,x0,x1);
  value=mpfr_regular_p(mid) ? rget_exp(mid) : 0;
  RF(mid);
  return value;
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irneg_r(y0, y1, x0, x1);
 @endcode
 @see rget_prec(), mpfr_neg(), irset_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irneg_r(y0, y1, x0, x1);
 @endcode
 @see rget_prec(), mpfr_neg(), irset_r()
 @endif
 */
void irneg_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(y0); p1=rget_prec(y1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  mpfr_neg(a0,x1,MPFR_RNDD); // lower bound
  mpfr_neg(a1,x0,MPFR_RNDU); // upper bound
  irset_r(y0,y1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Symmetric bounds around zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU, MPFR_RNDD.
 @code{.c}
 irpm(y0, y1, x);
 @endcode
 @see mpfr_abs(), mpfr_neg()
 @else
 @brief ゼロを中心とする対称区間。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU, MPFR_RNDD。
 @code{.c}
 irpm(y0, y1, x);
 @endcode
 @see mpfr_abs(), mpfr_neg()
 @endif
 */
void irpm(rmulti *y0, rmulti *y1, rmulti *x)
{
  mpfr_abs(y1,x, MPFR_RNDU); // uppper bound
  mpfr_neg(y0,y1,MPFR_RNDD); // lower bound
}

/**
 @if en
 @brief Midpoint and radius.
 @param[out] mid Midpoint.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 irmr(mid, rad, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add(), irset_r()
 @else
 @brief 中点と半径。
 @param[out] mid 中点。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 irmr(mid, rad, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add(), irset_r()
 @endif
 */
void irmr(rmulti *mid, rmulti *rad, rmulti *x0, rmulti *x1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(mid); p1=rget_prec(rad); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  mpfr_sub(a0,x1,x0,MPFR_RNDU);    // a0=(x1-x0) by upper
  mpfr_mul_d(a0,a0,0.5,MPFR_RNDU); // a0=(x1-x0)/2 by upper
  mpfr_add(a0,a0,x0,MPFR_RNDU);    // a0=x0+(x1-x0)/2 by upper
  mpfr_sub(a1,a0,x0,MPFR_RNDU);    // a1=(x1-x0)/2 by upper
  irset_r(mid,rad,a0,a1);          // [mid,rad]=[a0,a1]
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Interval midpoint `(x0+x1)/2`.
 @param[out] mid Midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 irmid_r(mid, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add()
 @else
 @brief 区間の中点 `(x0+x1)/2`。
 @param[out] mid 中点。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 irmid_r(mid, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add()
 @endif
 */
void irmid_r(rmulti *mid, rmulti *x0, rmulti *x1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=rget_prec(mid);
  RA(a0,prec); RA(a1,prec);
  mpfr_sub(a0,x1,x0,MPFR_RNDU);    // a0=(x1-x0) by upper
  mpfr_mul_d(a0,a0,0.5,MPFR_RNDU); // a0=(x1-x0)/2 by upper
  mpfr_add(mid,a0,x0,MPFR_RNDU);   // mid=x0+(x1-x0)/2 by upper
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Interval radius `(x1-x0)/2`.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 irrad_r(rad, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add()
 @else
 @brief 区間の半径 `(x1-x0)/2`。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 irrad_r(rad, x0, x1);
 @endcode
 @see rget_prec(), mpfr_sub(), mpfr_mul_d(), mpfr_add()
 @endif
 */
void irrad_r(rmulti *rad, rmulti *x0, rmulti *x1)
{
  int prec;
  rmulti *a0=NULL;
  prec=rget_prec(rad);
  RA(a0,prec);
  mpfr_sub(a0,x1,x0,MPFR_RNDU);    // a0=(x1-x0) by upper
  mpfr_mul_d(a0,a0,0.5,MPFR_RNDU); // a0=(x1-x0)/2 by upper
  mpfr_add(a0,a0,x0,MPFR_RNDU);    // a0=x0+(x1-x0)/2 by upper
  mpfr_sub(rad,a0,x0,MPFR_RNDU);   // rad=(x1-x0)/2 by upper
  RF(a0); 
}

/**
 @if en
 @brief Interval magnitude.
 @param[out] mag Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irmag_r(mag, x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irabs_r()
 @else
 @brief 区間の絶対値の上限。
 @param[out] mag 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmag_r(mag, x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irabs_r()
 @endif
 */
void irmag_r(rmulti *mag, rmulti *x0, rmulti *x1)
{
  rmulti *mig=NULL;
  mig=rallocate_prec(rget_prec(x0));
  irabs_r(mig,mag,x0,x1);
  RF(mig);
}

/**
 @if en
 @brief Interval mignitude.
 @param[out] mig Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irmig_r(mig, x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irabs_r()
 @else
 @brief 区間の絶対値の下限。
 @param[out] mig 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmig_r(mig, x0, x1);
 @endcode
 @see rallocate_prec(), rget_prec(), irabs_r()
 @endif
 */
void irmig_r(rmulti *mig, rmulti *x0, rmulti *x1)
{
  rmulti *mag=NULL;
  mag=rallocate_prec(rget_prec(x1));
  irabs_r(mig,mag,x0,x1);
  RF(mag);
}
/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @warning A strict crossing of zero produces two NaNs.
 @code{.c}
 irinv_r(z0, z1, x0, x1);
 @endcode
 @see rget_sgn(), rset_nan(), mpfr_d_div()
 @else
 @brief 逆数 `1/x`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @warning 下端が負、上端が正のとき両端を NaN にする。
 @code{.c}
 irinv_r(z0, z1, x0, x1);
 @endcode
 @see rget_sgn(), rset_nan(), mpfr_d_div()
 @endif
 */
void irinv_r(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1)
{
  if(rget_sgn(x0)<0 && rget_sgn(x1)>0){    
    rset_nan(z0); rset_nan(z1); // return nan if divided by 0
  }else{
    mpfr_d_div(z0,1,x1,MPFR_RNDD); // lower bound
    mpfr_d_div(z1,1,x0,MPFR_RNDU); // upper bound
  } 
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU, MPFR_RNDD.
 @code{.c}
 irabs_r(y0, y1, x0, x1);
 @endcode
 @see iris_nan(), gt_rr(), rset_nan(), ris_positive(), irset_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU, MPFR_RNDD。
 @code{.c}
 irabs_r(y0, y1, x0, x1);
 @endcode
 @see iris_nan(), gt_rr(), rset_nan(), ris_positive(), irset_r()
 @endif
 */
void irabs_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  if(iris_nan(x0,x1) || gt_rr(x0,x1)){ rset_nan(y0); rset_nan(y1); return; }  
  else if(ris_positive(x0) && ris_positive(x1)){ irset_r(y0,y1,x0,x1); }
  else if(ris_negative(x0) && ris_negative(x1)){ irneg_r(y0,y1,x0,x1); }
  else{
    p0=rget_prec(y0); p1=rget_prec(y1); prec=MAX2(p0,p1);
    RA(a0,prec); RA(a1,prec);
    mpfr_abs(a0,x0,MPFR_RNDU);
    mpfr_abs(a1,x1,MPFR_RNDU);
    if(ge_rr(a0,a1)){ mpfr_set(y1,a0,MPFR_RNDU); }
    else            { mpfr_set(y1,a1,MPFR_RNDU); }
    mpfr_set_d(y0,0,MPFR_RNDD);
    RF(a0); RF(a1);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irsqrt_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_sqrt()
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irsqrt_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_sqrt()
 @endif
 */
void irsqrt_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_sqrt(y0,x0,MPFR_RNDD); // lower bound
  mpfr_sqrt(y1,x1,MPFR_RNDU); // upper bound
}

/** @} */

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the predicate `(ris_nan(x0)||ris_nan(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = iris_nan(x0, x1);
 @endcode
 @see ris_nan()
 @else
 @brief 条件判定 `(ris_nan(x0)||ris_nan(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = iris_nan(x0, x1);
 @endcode
 @see ris_nan()
 @endif
 */
int iris_nan(rmulti *x0, rmulti *x1)
{
    return (ris_nan(x0) || ris_nan(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(ris_inf(x0)||ris_inf(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = iris_inf(x0, x1);
 @endcode
 @see ris_inf()
 @else
 @brief 条件判定 `(ris_inf(x0)||ris_inf(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = iris_inf(x0, x1);
 @endcode
 @see ris_inf()
 @endif
 */
int iris_inf(rmulti *x0, rmulti *x1)
{
    return (ris_inf(x0) || ris_inf(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(ris_number(x0)&&ris_number(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = iris_number(x0, x1);
 @endcode
 @see ris_number()
 @else
 @brief 条件判定 `(ris_number(x0)&&ris_number(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = iris_number(x0, x1);
 @endcode
 @see ris_number()
 @endif
 */
int iris_number(rmulti *x0, rmulti *x1)
{
    return (ris_number(x0) && ris_number(x1));
}

/**
 @if en
 @brief Evaluate the predicate `iris_number(x0,x1)`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = iris_finite(x0, x1);
 @endcode
 @see irmulti.c
 @else
 @brief 条件判定 `iris_number(x0,x1)`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = iris_finite(x0, x1);
 @endcode
 @see irmulti.c
 @endif
 */
int iris_finite(rmulti *x0, rmulti *x1)
{
  return iris_number(x0,x1);
}

/////////////////////////////////////////////////////////////

/** @name irmulti型の２入力の数学演算子 */
/** @{ */

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 iradd_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 iradd_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add()
 @endif
 */
void iradd_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  mpfr_add(z0,x0,y0,MPFR_RNDD); // lower bound
  mpfr_add(z1,x1,y1,MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 iradd_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 iradd_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @endif
 */
void iradd_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  mpfr_add_d(z0,y0,x0,MPFR_RNDD); // lower bound
  mpfr_add_d(z1,y1,x1,MPFR_RNDU); // upper bound
}
/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 iradd_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 iradd_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @endif
 */
void iradd_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  mpfr_add_d(z0,x0,y0,MPFR_RNDD); // lower bound
  mpfr_add_d(z1,x1,y1,MPFR_RNDU); // upper bound
}

///////////////////////////////////

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 2.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU. Failure path: LIBIS_FAIL.
 @code{.c}
 irsub_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see mpfr_sub(), irset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 2。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 irsub_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see mpfr_sub(), irset_r()
 @endif
 */
void irsub_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<2' in irsub_ws().\n",n_rws); }
  mpfr_sub(rws[0],x0,y1,MPFR_RNDD); // lower bound
  mpfr_sub(rws[1],x1,y0,MPFR_RNDU); // upper bound
  irset_r(z0,z1,rws[0],rws[1]);
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irsub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), mpfr_sub(), irset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irsub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), mpfr_sub(), irset_r()
 @endif
 */
void irsub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  mpfr_sub(a0,x0,y1,MPFR_RNDD); // lower bound
  mpfr_sub(a1,x1,y0,MPFR_RNDU); // upper bound
  irset_r(z0,z1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irsub_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irsub_rr()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irsub_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irsub_rr()
 @endif
 */
void irsub_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,y0,y1);
  irsub_rr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irsub_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irsub_rr()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irsub_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irsub_rr()
 @endif
 */
void irsub_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,x0,x1);
  irsub_rr(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

///////////////////////////////////

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 4.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU. Failure path: LIBIS_FAIL.
 @code{.c}
 irmul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see rget_sgn(), mpfr_mul(), le_rr(), mpfr_set(), ge_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 4。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 irmul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see rget_sgn(), mpfr_mul(), le_rr(), mpfr_set(), ge_rr()
 @endif
 */
void irmul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<4){ ERROR_EXIT("Error `n_rws=%d<4' in irmul_ws().\n",n_rws); }
  if(rget_sgn(x0)>0){
    if     (rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y0,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x0,y1,MPFR_RNDU); }
    else                   { mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
  }else if(rget_sgn(x1)<0){
    if     (rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x1,y0,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y1,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
    else                   { mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
  }else{
    if     (rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
    else{
      mpfr_mul(rws[2],x0,y1,MPFR_RNDD);
      mpfr_mul(rws[3],x1,y0,MPFR_RNDD);
      if(le_rr(rws[2],rws[3])){ mpfr_set(rws[0],rws[2],MPFR_RNDD); }else{ mpfr_set(rws[0],rws[3],MPFR_RNDD); }
      mpfr_mul(rws[2],x0,y0,MPFR_RNDU);
      mpfr_mul(rws[3],x1,y1,MPFR_RNDU);
      if(ge_rr(rws[2],rws[3])){ mpfr_set(rws[1],rws[2],MPFR_RNDU); }else{ mpfr_set(rws[1],rws[3],MPFR_RNDU); }
    }
  }
  irset_r(z0,z1,rws[0],rws[1]);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irmul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), rget_sgn(), mpfr_mul(), le_rr(), mpfr_set()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irmul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), rget_sgn(), mpfr_mul(), le_rr(), mpfr_set()
 @endif
 */
void irmul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  rmulti *Z0=NULL,*Z1=NULL,*a=NULL,*b=NULL;
  int p0,p1,prec;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(Z0,prec); RA(Z1,prec); RA(a,prec); RA(b,prec);
  if(rget_sgn(x0)>0){
    if     (rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y0,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x0,y1,MPFR_RNDU); }
    else                   { mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
  }else if(rget_sgn(x1)<0){
    if     (rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x1,y0,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y1,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
    else                   { mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
  }else{
    if     (rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
    else{
      mpfr_mul(a,x0,y1,MPFR_RNDD);
      mpfr_mul(b,x1,y0,MPFR_RNDD);
      if(le_rr(a,b)){ mpfr_set(Z0,a,MPFR_RNDD); }else{ mpfr_set(Z0,b,MPFR_RNDD); }
      mpfr_mul(a,x0,y0,MPFR_RNDU);
      mpfr_mul(b,x1,y1,MPFR_RNDU);
      if(ge_rr(a,b)){ mpfr_set(Z1,a,MPFR_RNDU); }else{ mpfr_set(Z1,b,MPFR_RNDU); }
    }
  }
  irset_r(z0,z1,Z0,Z1);
  RF(Z0); RF(Z1); RF(a); RF(b);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irmul_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irmul_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irmul_rr()
 @endif
 */
void irmul_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,y0,y1);
  irmul_rr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irmul_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irmul_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irmul_rr()
 @endif
 */
void irmul_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,x0,x1);
  irmul_rr(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 irdiv_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), rget_sgn(), mpfr_div(), rset_nan(), irset_r()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 irdiv_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), rget_sgn(), mpfr_div(), rset_nan(), irset_r()
 @endif
 */
void irdiv_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  rmulti *Z0=NULL,*Z1=NULL;
  int p0,p1,prec;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(Z0,prec); RA(Z1,prec);
  if(rget_sgn(x0)>0){
    if     (rget_sgn(y0)>0){ mpfr_div(Z0,x0,y1,MPFR_RNDD); mpfr_div(Z1,x1,y0,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_div(Z0,x1,y1,MPFR_RNDD); mpfr_div(Z1,x0,y0,MPFR_RNDU); }
    else                   { rset_nan(Z0); rset_nan(Z1); } // return nan if devided by 0
  }else if(rget_sgn(x1)<0){
    if     (rget_sgn(y0)>0){ mpfr_div(Z0,x0,y0,MPFR_RNDD); mpfr_div(Z1,x1,y1,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_div(Z0,x1,y0,MPFR_RNDD); mpfr_div(Z1,x0,y1,MPFR_RNDU); }
    else                   { rset_nan(Z0); rset_nan(Z1); } // return nan if devided by 0
  }else{
    if     (rget_sgn(y0)>0){ mpfr_div(Z0,x0,y0,MPFR_RNDD); mpfr_div(Z1,x1,y0,MPFR_RNDU); }
    else if(rget_sgn(y1)<0){ mpfr_div(Z0,x1,y1,MPFR_RNDD); mpfr_div(Z1,x0,y1,MPFR_RNDU); }
    else                   { rset_nan(Z0); rset_nan(Z1); } // return nan if devided by 0
  }
  irset_r(z0,z1,Z0,Z1);
  RF(Z0); RF(Z1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irdiv_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irdiv_rr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irdiv_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irdiv_rr()
 @endif
 */
void irdiv_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,y0,y1);
  irdiv_rr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 irdiv_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irdiv_rr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 irdiv_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irset_d(), irdiv_rr()
 @endif
 */
void irdiv_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,x0,x1);
  irdiv_rr(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

///////////////////////////////////

/**
 @if en
 @brief Select the larger operand.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irmax2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see ge_irr(), irset_r()
 @else
 @brief 大きい方の選択。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmax2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see ge_irr(), irset_r()
 @endif
 */
void irmax2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  if(ge_irr(x0,x1,y0,y1)){ irset_r(z0,z1,x0,x1); }
  else                   { irset_r(z0,z1,y0,y1); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irmin2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see le_irr(), irset_r()
 @else
 @brief 小さい方の選択。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmin2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see le_irr(), irset_r()
 @endif
 */
void irmin2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  if(le_irr(x0,x1,y0,y1)){ irset_r(z0,z1,x0,x1); }
  else                   { irset_r(z0,z1,y0,y1); }
}

///////////////////////////////////

/**
 @if en
 @brief Expand bounds by y.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 iradd_pm_rr(z0, z1, x0, x1, y);
 @endcode
 @see mpfr_sub(), mpfr_add()
 @else
 @brief y による両端の拡張。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 iradd_pm_rr(z0, z1, x0, x1, y);
 @endcode
 @see mpfr_sub(), mpfr_add()
 @endif
 */
void iradd_pm_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y)
{
  mpfr_sub(z0,x0,y,MPFR_RNDD); // lower bound
  mpfr_add(z1,x1,y,MPFR_RNDU); // upper bound
}



/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 iradd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irmul_rr(), iradd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 iradd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irmul_rr(), iradd_rr()
 @endif
 */
void iradd_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irmul_rr(a0,a1,x0,x1,y0,y1); // a=x*y
  iradd_rr(z0,z1,z0,z1,a0,a1); // z=z+x*y
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 6.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 iradd_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irmul_rr_ws(), iradd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 6。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 iradd_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irmul_rr_ws(), iradd_rr()
 @endif
 */
void iradd_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<6){ ERROR_EXIT("Error `n_rws=%d<6' in iradd_mul_ws().\n",n_rws); }
  irmul_rr_ws(rws[0],rws[1],x0,x1,y0,y1,n_rws-2,rws+2); // a=x*y
  iradd_rr(z0,z1,z0,z1,rws[0],rws[1]); // z=z+x*y
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irsub_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irmul_rr(), irsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irsub_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see rget_prec(), irmul_rr(), irsub_rr()
 @endif
 */
void irsub_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=rget_prec(z0); p1=rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  irmul_rr(a0,a1,x0,x1,y0,y1); // a=x*y
  irsub_rr(z0,z1,z0,z1,a0,a1); // z=z-x*y
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 6.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 irsub_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irmul_rr_ws(), irsub_rr_ws()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 6。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 irsub_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irmul_rr_ws(), irsub_rr_ws()
 @endif
 */
void irsub_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<6){ ERROR_EXIT("Error `n_rws=%d<6' in irsub_mul_ws().\n",n_rws); }
  irmul_rr_ws(rws[0],rws[1],x0,x1,y0,y1,n_rws-2,rws+2); // a=x*y
  irsub_rr_ws(z0,z1,z0,z1,rws[0],rws[1],n_rws-2,rws+2); // z=z-x*y
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irabs_sub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irabs_r()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irabs_sub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irabs_r()
 @endif
 */
void irabs_sub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  irsub_rr(z0,z1,x0,x1,y0,y1);
  irabs_r(z0,z1,z0,z1);
}

/**
 @if en
 @brief Enclose the integer power of an interval, including zero for an even positive power across zero.
 @param[out] y0 Lower bound rounded down at its own precision.
 @param[out] y1 Upper bound rounded up at its own precision.
 @param[in] x0 Lower input endpoint.
 @param[in] x1 Upper input endpoint.
 @param[in] n Signed exponent. Zero gives [1,1] for a valid base.
 All objects are borrowed. The two outputs must differ but may alias inputs.
 Reversed bounds, NaNs or negative powers across zero give two NaNs. No return status.
 @see MPFR mpfr_pow_ui, Moore et al., Introduction to Interval Analysis, samples/c/interval.c.
 @else
 @brief 整数べき乗 [y0,y1]=[x0,x1]^n。出力は入力と共用可。上下限は別変数とする。
 @details 負の指数では正のべきの逆数を取り、ゼロを含む分母は NaN とする。
 @param[out] y0 自身の精度で下向きに丸める下限。
 @param[out] y1 自身の精度で上向きに丸める上限。
 @param[in] x0 入力下限。
 @param[in] x1 入力上限。
 @param[in] n 整数指数。正常な区間の 0 乗は [1,1]。
 逆順や NaN 入力では両端 NaN。全変数は呼出側所有。戻り値なし。MPFR の mpfr_pow_ui、Moore ほかの区間解析書と samples/c/interval.c 参照。
 @endif
 */
void irpow_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int n)
{
  int p0=rget_prec(y0),p1=rget_prec(y1),prec=MAX2(p0,p1);
  unsigned long power=n<0 ? 0UL-(unsigned long)n : (unsigned long)n;
  rmulti *lo=NULL,*hi=NULL,*tmp=NULL;
  RA(lo,prec); RA(hi,prec); RA(tmp,prec);
  /* Both endpoints must be read before either output is written. */
  if(mpfr_nan_p(x0) || mpfr_nan_p(x1) || mpfr_greater_p(x0,x1)){
    rset_nan(lo); rset_nan(hi);
  }else if(power==0 || power%2 || rget_sgn(x0)>0){
    mpfr_pow_ui(lo,x0,power,MPFR_RNDD);
    mpfr_pow_ui(hi,x1,power,MPFR_RNDU);
  }else if(rget_sgn(x1)<0){
    mpfr_pow_ui(lo,x1,power,MPFR_RNDD);
    mpfr_pow_ui(hi,x0,power,MPFR_RNDU);
  }else{
    rset_zero(lo);
    mpfr_pow_ui(hi,x0,power,MPFR_RNDU);
    mpfr_pow_ui(tmp,x1,power,MPFR_RNDU);
    if(mpfr_greater_p(tmp,hi)){ mpfr_set(hi,tmp,MPFR_RNDU); }
  }
  if(n<0){
    rset_d(tmp,1);
    irdiv_rr(y0,y1,tmp,tmp,lo,hi);
  }else{
    irset_r(y0,y1,lo,hi);
  }
  RF(tmp); RF(lo); RF(hi);
}

/** @} */

//////////////////////////////////////////////////////

/** @name irmulti型の判定に関する関数 */
/** @{ */

/**
 @if en
 @brief Test whether Y lies in X.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Test whether Y lies in X (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = ir_in_ir(y0, y1, x0, x1);
 @endcode
 @see le_rr()
 @else
 @brief Y が X に含まれるかの判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return Y が X に含まれるかの判定（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = ir_in_ir(y0, y1, x0, x1);
 @endcode
 @see le_rr()
 @endif
 */
int ir_in_ir(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  return (le_rr(x0,y0) && le_rr(y1,x1));
}

/**
 @if en
 @brief Test containment in the symmetric bounds of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x Input value.
 @return Test containment in the symmetric bounds of x (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = ir_in_irpm(y0, y1, x);
 @endcode
 @see rallocate_prec(), rget_prec(), irpm(), le_rr(), rmfree()
 @else
 @brief x の対称区間への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x 入力値。
 @return x の対称区間への包含判定（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = ir_in_irpm(y0, y1, x);
 @endcode
 @see rallocate_prec(), rget_prec(), irpm(), le_rr(), rmfree()
 @endif
 */
int ir_in_irpm(rmulti *y0, rmulti *y1, rmulti *x)
{
  int value;
  rmulti *z0=NULL,*z1=NULL;
  z0=rallocate_prec(rget_prec(x)); z1=rallocate_prec(rget_prec(x));
  irpm(z0,z1,x);
  value=(le_rr(z0,y0) && le_rr(y1,z1));
  z0=rmfree(z0); z1=rmfree(z1);
  return value;
}

/** @} */


//////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Compare interval operands via cmp_rr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_rr().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_rr()
 @else
 @brief cmp_rr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_rr() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_rr()
 @endif
 */
int cmp_irr(rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,p,value;
  rmulti *mx=NULL,*my=NULL;
  p0=rget_prec(x0); p1=rget_prec(x1); p=MAX2(p0,p1); RA(mx,p);
  p0=rget_prec(y0); p1=rget_prec(y1); p=MAX2(p0,p1); RA(my,p);
  irmid_r(mx,x0,x1);
  irmid_r(my,y0,y1);
  value=cmp_rr(mx,my);
  RF(mx); RF(my);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_irr().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief cmp_irr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_irr() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int cmp_ird(rmulti *x0, rmulti *x1, double y0, double y1)
{
  int value;
  rmulti *a0=NULL,*a1=NULL;
  RA(a0,rget_prec(x0)); RA(a1,rget_prec(x1));
  irset_d(a0,a1,y0,y1);
  value=cmp_irr(x0,x1,a0,a1);
  RF(a0); RF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_irr().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief cmp_irr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_irr() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int cmp_idr(double x0, double x1, rmulti *y0, rmulti *y1)
{
  int value;
  rmulti *a0=NULL,*a1=NULL;
  RA(a0,rget_prec(y0)); RA(a1,rget_prec(y1));
  irset_d(a0,a1,x0,x1);
  value=cmp_irr(a0,a1,y0,y1);
  RF(a0); RF(a1);
  return value;
}

/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int eq_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int eq_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int eq_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int ne_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int ne_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int ne_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int gt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int gt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int gt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int ge_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int ge_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int ge_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int lt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int lt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int lt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_irr(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irr(x0, x1, y0, y1);
 @endcode
 @see cmp_irr()
 @endif
 */
int le_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_irr(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_ird(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_ird(x0, x1, y0, y1);
 @endcode
 @see cmp_ird()
 @endif
 */
int le_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!ris_nan(x0) && !ris_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_ird(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_idr(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idr(x0, x1, y0, y1);
 @endcode
 @see cmp_idr()
 @endif
 */
int le_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_idr(x0,x1,y0,y1)<=0); }

/** @} */

//////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
 @brief
 */
/** @} */


//EOF
