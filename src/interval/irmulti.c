/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <float.h>
#include"is_rmat.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_func.h"

/**
 @file irmulti.c
 @if en
 @brief Scalar operations for multiple-precision real intervals.
 @see @ref irvec.c, @ref irmat.c
 @else
 @brief 多倍長精度の実区間を用いたスカラー演算。
 @see @ref irvec.c, @ref irmat.c
 @endif
 */


#define RA(X,P) ((X)=libis_rallocate_prec(P))
#define CA(X,P) ((X)=libis_callocate_prec(P))
#define RF(X) ((X)=libis_rmfree(X))
#define CF(X) ((X)=libis_cmfree(X))
#define RAr(X,P) ((X)=libis_rallocate_prec(libis_rget_prec(P)))
#define CAr(X,P) ((X)=libis_callocate_prec(libis_rget_prec(P)))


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
 libis_irset_r(y0, y1, x0, x1);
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
 libis_irset_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_set()
 @endif
 */
void libis_irset_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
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
 libis_irset_dr(y0, y1, x0, x1);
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
 libis_irset_dr(y0, y1, x0, x1);
 @endcode
 @see mpfr_set_d(), mpfr_set()
 @endif
 */
void libis_irset_dr(rmulti *y0, rmulti *y1, double x0, rmulti *x1)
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
 libis_irset_rd(y0, y1, x0, x1);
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
 libis_irset_rd(y0, y1, x0, x1);
 @endcode
 @see mpfr_set(), mpfr_set_d()
 @endif
 */
void libis_irset_rd(rmulti *y0, rmulti *y1, rmulti *x0, double x1)
{
  mpfr_set  (y0,x0,MPFR_RNDD); // lower bound
  mpfr_set_d(y1,x1,MPFR_RNDU); // upper bound
}

/**
 @if en
 @brief Enclose two double endpoints at the respective output precisions.
 @param[out] y0 Lower endpoint rounded down.
 @param[out] y1 Distinct upper endpoint rounded up.
 @param[in] x0 Lower double.
 @param[in] x1 Upper double, at least x0. Ordering is not checked.
 @details Both destinations must be initialized and remain caller-owned. No return value.
 @see MPFR mpfr_set_d and samples/c/interval.c.
 @code{.c}
 libis_irset_d(y0, y1, x0, x1);
 @endcode
 @else
 @brief 倍精度の両端点を出力先の各精度で外向きに丸める。
 @param[out] y0 下向き丸めの下限。
 @param[out] y1 上向き丸めの上限。y0 とは別領域。
 @param[in] x0 入力下限。
 @param[in] x1 入力上限。x0 以上とする。大小関係は検査しない。
 @details 呼出側で初期化した各出力の精度を使う。戻り値なし。
 @see MPFR mpfr_set_d, samples/c/interval.c
 @code{.c}
 libis_irset_d(y0, y1, x0, x1);
 @endcode
 @endif
 */
void libis_irset_d(rmulti *y0, rmulti *y1, double x0, double x1)
{
  mpfr_set_d(y0,x0,MPFR_RNDD); // lower bound
  mpfr_set_d(y1,x1,MPFR_RNDU); // upper bound
}


/**
 @if en
 @brief Parse decimal bounds with outward rounding, including a single point. Only the real component is retained.
 @param[out] x0 Lower endpoint.
 @param[out] x1 Upper endpoint.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irset_s(x0, x1, s);
 @endcode
 @see libis_rget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irset_r()
 @else
 @brief 単一値も含め、十進表記を外向きに丸めて区間に変換。実部のみを取り出す。
 @param[out] x0 下端。
 @param[out] x1 上端。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irset_s(x0, x1, s);
 @endcode
 @see libis_rget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irset_r()
 @endif
 */
void libis_irset_s(rmulti *x0, rmulti *x1, char *s)
{
  int p0,p1,prec;
  cmulti *a0=NULL,*a1=NULL;
  NULL_EXC3(x0,x1,s);
  p0=libis_rget_prec(x0); p1=libis_rget_prec(x1); prec=MAX2(p0,p1);
  a0=libis_callocate_prec(prec);
  a1=libis_callocate_prec(prec);
  libis_icset_s(a0,a1,s);
  libis_irset_r(x0,x1,C_R(a0),C_R(a1));
  libis_cmfree(a0); libis_cmfree(a1);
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
 libis_irintfloor_r(y0, y1, x0, x1);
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
 libis_irintfloor_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_floor()
 @endif
 */
void libis_irintfloor_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_floor(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_floor(y1,x1,MPFR_RNDU);  // upper bound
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
 libis_irintceil_r(y0, y1, x0, x1);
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
 libis_irintceil_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_ceil()
 @endif
 */
void libis_irintceil_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_ceil(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_ceil(y1,x1,MPFR_RNDU);  // upper bound
}


/**
 @if en
 @brief Round to the nearest integer, breaking ties away from zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 libis_irintround_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_round()
 @else
 @brief 最も近い整数に丸める。ちょうど中間ならゼロから遠い方を選ぶ。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 libis_irintround_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_round()
 @endif
 */
void libis_irintround_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_round(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_round(y1,x1,MPFR_RNDU);  // upper bound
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
 libis_irinttrunc_r(y0, y1, x0, x1);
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
 libis_irinttrunc_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_rint_trunc()
 @endif
 */
void libis_irinttrunc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_rint_trunc(y0,x0,MPFR_RNDD); // lower bound
  mpfr_rint_trunc(y1,x1,MPFR_RNDU);  // upper bound
}

/**
 @if en
 @brief Decimal digit adjustment using midpoint magnitude, or maximum endpoint magnitude for a zero midpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Significant digit count. Nonpositive counts give signed zeros for finite endpoints. A component with a nonfinite endpoint is copied instead.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irtrunc10_r(y0, y1, x0, x1, digits);
 @endcode
 @see libis_rget_prec(), libis_irmid_r(), libis_rabs_r(), libis_rlog10_r(), libis_rfloor_r()
 @else
 @brief 十進桁数の調整。中点の絶対値を基準とし、中点が零なら両端の絶対値の最大を使う。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 有効桁数。両端が有限なら 0 以下の指定で符号付きの零を返す。非有限の端点を含む成分はそのまま複写する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irtrunc10_r(y0, y1, x0, x1, digits);
 @endcode
 @see libis_rget_prec(), libis_irmid_r(), libis_rabs_r(), libis_rlog10_r(), libis_rfloor_r()
 @endif
 */
void libis_irtrunc10_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits)
{
  int p0,p1,prec;
  rmulti *mid=NULL,*a=NULL;
  /* A zero component has no digit scale and is already exact. */
  if(!mpfr_number_p(x0) || !mpfr_number_p(x1) || (mpfr_zero_p(x0) && mpfr_zero_p(x1))){ libis_irset_r(y0,y1,x0,x1); return; }
  if(digits<=0){
    mpfr_set_zero(y0,mpfr_signbit(x0) ? -1 : 1);
    mpfr_set_zero(y1,mpfr_signbit(x1) ? -1 : 1);
    return;
  }
  p0=libis_rget_prec(y0); p1=libis_rget_prec(y1); prec=MAX2(p0,p1);
  RA(mid,prec); RA(a,prec);
  // scale = |midpoint|, or the maximum endpoint magnitude for a zero midpoint.
  // a=10^(floor(log10(scale)))-(digits-1))
  libis_irmid_r(mid,x0,x1);
  if(mpfr_zero_p(mid)) libis_irmag_r(mid,x0,x1);
  libis_rabs_r(a,mid); libis_rlog10_r(a,a); libis_rfloor_r(a,a); libis_rsub_rd(a,a,digits-1); libis_rexp10_r(a,a);
  if(mpfr_zero_p(a)){ libis_irset_r(y0,y1,x0,x1); RF(mid); RF(a); return; }
  // y=fix(x/a)*a
  libis_irdiv_rr(y0,y1,x0,x1,a,a); libis_irinttrunc_r(y0,y1,y0,y1); libis_irmul_rr(y0,y1,y0,y1,a,a);
  RF(mid); RF(a);
}

/**
 @if en
 @brief Binary digit adjustment using midpoint magnitude, or maximum endpoint magnitude for a zero midpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Significant digit count. Nonpositive counts give signed zeros for finite endpoints. A component with a nonfinite endpoint is copied instead.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irtrunc2_r(y0, y1, x0, x1, digits);
 @endcode
 @see libis_rget_prec(), libis_irmid_r(), libis_rabs_r(), libis_rlog2_r(), libis_rfloor_r()
 @else
 @brief 二進桁数の調整。中点の絶対値を基準とし、中点が零なら両端の絶対値の最大を使う。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 有効桁数。両端が有限なら 0 以下の指定で符号付きの零を返す。非有限の端点を含む成分はそのまま複写する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irtrunc2_r(y0, y1, x0, x1, digits);
 @endcode
 @see libis_rget_prec(), libis_irmid_r(), libis_rabs_r(), libis_rlog2_r(), libis_rfloor_r()
 @endif
 */
void libis_irtrunc2_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits)
{
  int p0,p1,prec;
  rmulti *mid=NULL,*a=NULL;
  /* A zero component has no digit scale and is already exact. */
  if(!mpfr_number_p(x0) || !mpfr_number_p(x1) || (mpfr_zero_p(x0) && mpfr_zero_p(x1))){ libis_irset_r(y0,y1,x0,x1); return; }
  if(digits<=0){
    mpfr_set_zero(y0,mpfr_signbit(x0) ? -1 : 1);
    mpfr_set_zero(y1,mpfr_signbit(x1) ? -1 : 1);
    return;
  }
  p0=libis_rget_prec(y0); p1=libis_rget_prec(y1); prec=MAX2(p0,p1);
  RA(mid,prec); RA(a,prec);
  // scale = |midpoint|, or the maximum endpoint magnitude for a zero midpoint.
  // a=2^(floor(log2(scale)))-(digits-1))
  libis_irmid_r(mid,x0,x1);
  if(mpfr_zero_p(mid)) libis_irmag_r(mid,x0,x1);
  libis_rabs_r(a,mid); libis_rlog2_r(a,a); libis_rfloor_r(a,a); libis_rsub_rd(a,a,digits-1); libis_rexp2_r(a,a);
  if(mpfr_zero_p(a)){ libis_irset_r(y0,y1,x0,x1); RF(mid); RF(a); return; }
  // y=fix(x/a)*a
  libis_irdiv_rr(y0,y1,x0,x1,a,a); libis_irinttrunc_r(y0,y1,y0,y1); libis_irmul_rr(y0,y1,y0,y1,a,a);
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
 int result = libis_irget_prec(x0, x1);
 @endcode
 @see libis_rget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_irget_prec(x0, x1);
 @endcode
 @see libis_rget_prec()
 @endif
 */
int libis_irget_prec(rmulti *x0, rmulti *x1)
{
  int p0,p1;
  p0=libis_rget_prec(x0);
  p1=libis_rget_prec(x1);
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
 int result = libis_irget_mid_sgn(x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irmid_r(), libis_rget_sgn()
 @else
 @brief 中点の符号。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_irget_mid_sgn(x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irmid_r(), libis_rget_sgn()
 @endif
 */
int libis_irget_mid_sgn(rmulti *x0, rmulti *x1)
{
  int value;
  rmulti *mid=NULL;
  mid=libis_rallocate_prec(MAX2(libis_rget_prec(x0),libis_rget_prec(x1)));
  libis_irmid_r(mid,x0,x1);
  value=libis_rget_sgn(mid);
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
 int result = libis_irget_mid_exp(x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irmid_r(), libis_rget_exp()
 @else
 @brief 中点の二進指数。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @note 中点がゼロまたは非有限値なら 0 を返す。
 @code{.c}
 int result = libis_irget_mid_exp(x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irmid_r(), libis_rget_exp()
 @endif
 */
int libis_irget_mid_exp(rmulti *x0, rmulti *x1)
{
  int value;
  rmulti *mid=NULL;
  mid=libis_rallocate_prec(MAX2(libis_rget_prec(x0),libis_rget_prec(x1)));
  libis_irmid_r(mid,x0,x1);
  value=mpfr_regular_p(mid) ? libis_rget_exp(mid) : 0;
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
 libis_irneg_r(y0, y1, x0, x1);
 @endcode
 @see libis_rget_prec(), mpfr_neg(), libis_irset_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 libis_irneg_r(y0, y1, x0, x1);
 @endcode
 @see libis_rget_prec(), mpfr_neg(), libis_irset_r()
 @endif
 */
void libis_irneg_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(y0); p1=libis_rget_prec(y1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  mpfr_neg(a0,x1,MPFR_RNDD); // lower bound
  mpfr_neg(a1,x0,MPFR_RNDU); // upper bound
  libis_irset_r(y0,y1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Enclose [−|x|, |x|] by rounding the upper bound up before negating it for the lower bound.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU, MPFR_RNDD.
 @code{.c}
 libis_irpm(y0, y1, x);
 @endcode
 @see mpfr_abs(), mpfr_neg()
 @else
 @brief 上端の絶対値 |x| を上向きに丸め、その符号を反転して下端を下向きに丸める。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU, MPFR_RNDD。
 @code{.c}
 libis_irpm(y0, y1, x);
 @endcode
 @see mpfr_abs(), mpfr_neg()
 @endif
 */
void libis_irpm(rmulti *y0, rmulti *y1, rmulti *x)
{
  mpfr_abs(y1,x, MPFR_RNDU); // upper bound
  mpfr_neg(y0,y1,MPFR_RNDD); // lower bound
}

/**
 @if en
 @brief Midpoint and an outward radius covering both endpoints from the stored midpoint.
 @param[out] mid Midpoint.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 libis_irmr(mid, rad, x0, x1);
 @endcode
 @see libis_irmid_r(), mpfr_sub(), mpfr_max()
 @else
 @brief 格納後の中点と、そこから両端を覆うよう上向きに丸めた半径。
 @param[out] mid 中点。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 libis_irmr(mid, rad, x0, x1);
 @endcode
 @see libis_irmid_r(), mpfr_sub(), mpfr_max()
 @endif
 */
void libis_irmr(rmulti *mid, rmulti *rad, rmulti *x0, rmulti *x1)
{
  rmulti *center=libis_rallocate_prec(libis_rget_prec(mid));
  rmulti *left=libis_rallocate_prec(libis_rget_prec(rad));
  rmulti *right=libis_rallocate_prec(libis_rget_prec(rad));
  libis_irmid_r(center,x0,x1);
  mpfr_sub(left,center,x0,MPFR_RNDU);
  mpfr_sub(right,x1,center,MPFR_RNDU);
  mpfr_max(rad,left,right,MPFR_RNDU);
  mpfr_set(mid,center,MPFR_RNDU);
  RF(center); RF(left); RF(right);
}

/**
 @if en
 @brief Interval midpoint `(x0+x1)/2`.
 @param[out] mid Midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 libis_irmid_r(mid, x0, x1);
 @endcode
 @see mpfr_add(), mpfr_div_2ui()
 @else
 @brief 区間の中点 `(x0+x1)/2`。
 @param[out] mid 中点。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 libis_irmid_r(mid, x0, x1);
 @endcode
 @see mpfr_add(), mpfr_div_2ui()
 @endif
 */
void libis_irmid_r(rmulti *mid, rmulti *x0, rmulti *x1)
{
  /* Add before halving to avoid losing a small midpoint across zero. */
  rmulti *sum=libis_rallocate_prec(libis_rget_prec(mid));
  mpfr_add(sum,x0,x1,MPFR_RNDU);
  if(mpfr_inf_p(sum) && mpfr_number_p(x0) && mpfr_number_p(x1)){
    mpfr_sub(sum,x1,x0,MPFR_RNDU);
    mpfr_div_2ui(sum,sum,1,MPFR_RNDU);
    mpfr_add(mid,sum,x0,MPFR_RNDU);
  }else{
    mpfr_div_2ui(mid,sum,1,MPFR_RNDU);
  }
  RF(sum);
}

/**
 @if en
 @brief Upper bound on the interval radius `(x1-x0)/2`.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. If the width overflows for finite inputs, halve the endpoints outward before subtraction.
 @code{.c}
 libis_irrad_r(rad, x0, x1);
 @endcode
 @see mpfr_sub(), mpfr_div_2ui()
 @else
 @brief 区間の半径 `(x1-x0)/2` を上向きに丸めた値。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 有限の入力で区間幅がオーバーフローするときは、各端点を外向き丸めで半分にしてから差を取る。
 @code{.c}
 libis_irrad_r(rad, x0, x1);
 @endcode
 @see mpfr_sub(), mpfr_div_2ui()
 @endif
 */
void libis_irrad_r(rmulti *rad, rmulti *x0, rmulti *x1)
{
  int prec=libis_rget_prec(rad);
  rmulti *width=libis_rallocate_prec(prec);
  mpfr_sub(width,x1,x0,MPFR_RNDU);
  if(mpfr_inf_p(width) && mpfr_number_p(x0) && mpfr_number_p(x1)){
    /* The half-width can be representable even when the width is not. */
    rmulti *lo=libis_rallocate_prec(prec);
    mpfr_div_2ui(lo,x0,1,MPFR_RNDD);
    mpfr_div_2ui(width,x1,1,MPFR_RNDU);
    mpfr_sub(rad,width,lo,MPFR_RNDU);
    RF(lo);
  }else{
    mpfr_div_2ui(rad,width,1,MPFR_RNDU);
  }
  RF(width);
}

/**
 @if en
 @brief Interval magnitude.
 @param[out] mag Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irmag_r(mag, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irabs_r()
 @else
 @brief 区間の絶対値の上限。
 @param[out] mag 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmag_r(mag, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irabs_r()
 @endif
 */
void libis_irmag_r(rmulti *mag, rmulti *x0, rmulti *x1)
{
  rmulti *mig=NULL;
  mig=libis_rallocate_prec(libis_rget_prec(x0));
  libis_irabs_r(mig,mag,x0,x1);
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
 libis_irmig_r(mig, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irabs_r()
 @else
 @brief 区間の絶対値の下限。
 @param[out] mig 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmig_r(mig, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irabs_r()
 @endif
 */
void libis_irmig_r(rmulti *mig, rmulti *x0, rmulti *x1)
{
  rmulti *mag=NULL;
  mag=libis_rallocate_prec(libis_rget_prec(x1));
  libis_irabs_r(mig,mag,x0,x1);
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
 @warning Reversed bounds, NaN inputs, a strict crossing of zero or [0,0] yields two NaNs. A single zero endpoint gives a one-sided infinite bound.
 @code{.c}
 libis_irinv_r(z0, z1, x0, x1);
 @endcode
 @see libis_iris_nan(), mpfr_sgn(), mpfr_ui_div()
 @else
 @brief 逆数 `1/x`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @warning 上下端が逆順、入力が NaN、零を内部に含む場合または [0,0] は両端を NaN にする。片端だけが零なら片側無限区間を返す。
 @code{.c}
 libis_irinv_r(z0, z1, x0, x1);
 @endcode
 @see libis_iris_nan(), mpfr_sgn(), mpfr_ui_div()
 @endif
 */
void libis_irinv_r(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1)
{
  if(libis_iris_nan(x0,x1) || mpfr_greater_p(x0,x1) ||
     (mpfr_sgn(x0)<0 && mpfr_sgn(x1)>0) ||
     (mpfr_zero_p(x0) && mpfr_zero_p(x1))){
    libis_rset_nan(z0); libis_rset_nan(z1);
    return;
  }
  rmulti *lower=libis_rallocate_prec(libis_rget_prec(z0));
  if(mpfr_zero_p(x1)) mpfr_set_inf(lower,-1);
  else mpfr_ui_div(lower,1,x1,MPFR_RNDD);
  if(mpfr_zero_p(x0)) mpfr_set_inf(z1,1);
  else mpfr_ui_div(z1,1,x0,MPFR_RNDU);
  mpfr_set(z0,lower,MPFR_RNDD);
  RF(lower);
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
 libis_irabs_r(y0, y1, x0, x1);
 @endcode
 @see libis_iris_nan(), libis_gt_rr(), libis_rset_nan(), libis_ris_positive(), libis_irset_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU, MPFR_RNDD。
 @code{.c}
 libis_irabs_r(y0, y1, x0, x1);
 @endcode
 @see libis_iris_nan(), libis_gt_rr(), libis_rset_nan(), libis_ris_positive(), libis_irset_r()
 @endif
 */
void libis_irabs_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  if(libis_iris_nan(x0,x1) || libis_gt_rr(x0,x1)){ libis_rset_nan(y0); libis_rset_nan(y1); return; }
  else if(libis_ris_positive(x0) && libis_ris_positive(x1)){ libis_irset_r(y0,y1,x0,x1); }
  else if(libis_ris_negative(x0) && libis_ris_negative(x1)){ libis_irneg_r(y0,y1,x0,x1); }
  else{
    p0=libis_rget_prec(y0); p1=libis_rget_prec(y1); prec=MAX2(p0,p1);
    RA(a0,prec); RA(a1,prec);
    mpfr_abs(a0,x0,MPFR_RNDU);
    mpfr_abs(a1,x1,MPFR_RNDU);
    if(libis_ge_rr(a0,a1)){ mpfr_set(y1,a0,MPFR_RNDU); }
    else            { mpfr_set(y1,a1,MPFR_RNDU); }
    mpfr_set_d(y0,0,MPFR_RNDD);
    RF(a0); RF(a1);
  }
}

/**
 @if en
 @brief Apply the square root to each endpoint. A negative endpoint gives NaN for that endpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 libis_irsqrt_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_sqrt()
 @else
 @brief 各端点の平方根を求める。負の端点に対応する出力は NaN となる。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 libis_irsqrt_r(y0, y1, x0, x1);
 @endcode
 @see mpfr_sqrt()
 @endif
 */
void libis_irsqrt_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  mpfr_sqrt(y0,x0,MPFR_RNDD); // lower bound
  mpfr_sqrt(y1,x1,MPFR_RNDU); // upper bound
}

/** @} */

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_nan(x0)||libis_ris_nan(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_iris_nan(x0, x1);
 @endcode
 @see libis_ris_nan()
 @else
 @brief 条件判定 `(libis_ris_nan(x0)||libis_ris_nan(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_iris_nan(x0, x1);
 @endcode
 @see libis_ris_nan()
 @endif
 */
int libis_iris_nan(rmulti *x0, rmulti *x1)
{
    return (libis_ris_nan(x0) || libis_ris_nan(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_inf(x0)||libis_ris_inf(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_iris_inf(x0, x1);
 @endcode
 @see libis_ris_inf()
 @else
 @brief 条件判定 `(libis_ris_inf(x0)||libis_ris_inf(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_iris_inf(x0, x1);
 @endcode
 @see libis_ris_inf()
 @endif
 */
int libis_iris_inf(rmulti *x0, rmulti *x1)
{
    return (libis_ris_inf(x0) || libis_ris_inf(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_number(x0)&&libis_ris_number(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_iris_number(x0, x1);
 @endcode
 @see libis_ris_number()
 @else
 @brief 条件判定 `(libis_ris_number(x0)&&libis_ris_number(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_iris_number(x0, x1);
 @endcode
 @see libis_ris_number()
 @endif
 */
int libis_iris_number(rmulti *x0, rmulti *x1)
{
    return (libis_ris_number(x0) && libis_ris_number(x1));
}

/**
 @if en
 @brief Evaluate the predicate `libis_iris_number(x0,x1)`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_iris_finite(x0, x1);
 @endcode
 @see irmulti.c
 @else
 @brief 条件判定 `libis_iris_number(x0,x1)`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_iris_finite(x0, x1);
 @endcode
 @see irmulti.c
 @endif
 */
int libis_iris_finite(rmulti *x0, rmulti *x1)
{
  return libis_iris_number(x0,x1);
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
 libis_iradd_rr(z0, z1, x0, x1, y0, y1);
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
 libis_iradd_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add()
 @endif
 */
void libis_iradd_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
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
 libis_iradd_dr(z0, z1, x0, x1, y0, y1);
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
 libis_iradd_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @endif
 */
void libis_iradd_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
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
 libis_iradd_rd(z0, z1, x0, x1, y0, y1);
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
 libis_iradd_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see mpfr_add_d()
 @endif
 */
void libis_iradd_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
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
 libis_irsub_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see mpfr_sub(), libis_irset_r()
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
 libis_irsub_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see mpfr_sub(), libis_irset_r()
 @endif
 */
void libis_irsub_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<2' in libis_irsub_rr_ws().\n",n_rws); }
  mpfr_sub(rws[0],x0,y1,MPFR_RNDD); // lower bound
  mpfr_sub(rws[1],x1,y0,MPFR_RNDU); // upper bound
  libis_irset_r(z0,z1,rws[0],rws[1]);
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
 libis_irsub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), mpfr_sub(), libis_irset_r()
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
 libis_irsub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), mpfr_sub(), libis_irset_r()
 @endif
 */
void libis_irsub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  mpfr_sub(a0,x0,y1,MPFR_RNDD); // lower bound
  mpfr_sub(a1,x1,y0,MPFR_RNDU); // upper bound
  libis_irset_r(z0,z1,a0,a1);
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
 libis_irsub_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irsub_rr()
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
 libis_irsub_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irsub_rr()
 @endif
 */
void libis_irsub_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,y0,y1);
  libis_irsub_rr(z0,z1,x0,x1,a0,a1);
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
 libis_irsub_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irsub_rr()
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
 libis_irsub_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irsub_rr()
 @endif
 */
void libis_irsub_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,x0,x1);
  libis_irsub_rr(z0,z1,a0,a1,y0,y1);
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
 libis_irmul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_rget_sgn(), mpfr_mul(), libis_le_rr(), mpfr_set(), libis_ge_rr()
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
 libis_irmul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_rget_sgn(), mpfr_mul(), libis_le_rr(), mpfr_set(), libis_ge_rr()
 @endif
 */
void libis_irmul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<4){ ERROR_EXIT("Error `n_rws=%d<4' in libis_irmul_rr_ws().\n",n_rws); }
  if(libis_rget_sgn(x0)>0){
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y0,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x0,y1,MPFR_RNDU); }
    else                   { mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
  }else if(libis_rget_sgn(x1)<0){
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x1,y0,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y1,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
    else                   { mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
  }else{
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(rws[0],x0,y1,MPFR_RNDD); mpfr_mul(rws[1],x1,y1,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(rws[0],x1,y0,MPFR_RNDD); mpfr_mul(rws[1],x0,y0,MPFR_RNDU); }
    else{
      mpfr_mul(rws[2],x0,y1,MPFR_RNDD);
      mpfr_mul(rws[3],x1,y0,MPFR_RNDD);
      if(libis_le_rr(rws[2],rws[3])){ mpfr_set(rws[0],rws[2],MPFR_RNDD); }else{ mpfr_set(rws[0],rws[3],MPFR_RNDD); }
      mpfr_mul(rws[2],x0,y0,MPFR_RNDU);
      mpfr_mul(rws[3],x1,y1,MPFR_RNDU);
      if(libis_ge_rr(rws[2],rws[3])){ mpfr_set(rws[1],rws[2],MPFR_RNDU); }else{ mpfr_set(rws[1],rws[3],MPFR_RNDU); }
    }
  }
  libis_irset_r(z0,z1,rws[0],rws[1]);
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
 libis_irmul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_rget_sgn(), mpfr_mul(), libis_le_rr(), mpfr_set()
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
 libis_irmul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_rget_sgn(), mpfr_mul(), libis_le_rr(), mpfr_set()
 @endif
 */
void libis_irmul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  rmulti *Z0=NULL,*Z1=NULL,*a=NULL,*b=NULL;
  int p0,p1,prec;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(Z0,prec); RA(Z1,prec); RA(a,prec); RA(b,prec);
  if(libis_rget_sgn(x0)>0){
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y0,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x0,y1,MPFR_RNDU); }
    else                   { mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
  }else if(libis_rget_sgn(x1)<0){
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x1,y0,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y1,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
    else                   { mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
  }else{
    if     (libis_rget_sgn(y0)>0){ mpfr_mul(Z0,x0,y1,MPFR_RNDD); mpfr_mul(Z1,x1,y1,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_mul(Z0,x1,y0,MPFR_RNDD); mpfr_mul(Z1,x0,y0,MPFR_RNDU); }
    else{
      mpfr_mul(a,x0,y1,MPFR_RNDD);
      mpfr_mul(b,x1,y0,MPFR_RNDD);
      if(libis_le_rr(a,b)){ mpfr_set(Z0,a,MPFR_RNDD); }else{ mpfr_set(Z0,b,MPFR_RNDD); }
      mpfr_mul(a,x0,y0,MPFR_RNDU);
      mpfr_mul(b,x1,y1,MPFR_RNDU);
      if(libis_ge_rr(a,b)){ mpfr_set(Z1,a,MPFR_RNDU); }else{ mpfr_set(Z1,b,MPFR_RNDU); }
    }
  }
  libis_irset_r(z0,z1,Z0,Z1);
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
 libis_irmul_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irmul_rr()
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
 libis_irmul_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irmul_rr()
 @endif
 */
void libis_irmul_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,y0,y1);
  libis_irmul_rr(z0,z1,x0,x1,a0,a1);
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
 libis_irmul_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irmul_rr()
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
 libis_irmul_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irmul_rr()
 @endif
 */
void libis_irmul_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,x0,x1);
  libis_irmul_rr(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Quotient `x / y`. A divisor interval containing zero gives NaN at both endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 libis_irdiv_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_rget_sgn(), mpfr_div(), libis_rset_nan(), libis_irset_r()
 @else
 @brief 商 `x / y`。除数区間が零を含む場合は両端とも NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 libis_irdiv_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_rget_sgn(), mpfr_div(), libis_rset_nan(), libis_irset_r()
 @endif
 */
void libis_irdiv_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  rmulti *Z0=NULL,*Z1=NULL;
  int p0,p1,prec;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(Z0,prec); RA(Z1,prec);
  if(libis_rget_sgn(x0)>0){
    if     (libis_rget_sgn(y0)>0){ mpfr_div(Z0,x0,y1,MPFR_RNDD); mpfr_div(Z1,x1,y0,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_div(Z0,x1,y1,MPFR_RNDD); mpfr_div(Z1,x0,y0,MPFR_RNDU); }
    else                   { libis_rset_nan(Z0); libis_rset_nan(Z1); } // The divisor contains zero.
  }else if(libis_rget_sgn(x1)<0){
    if     (libis_rget_sgn(y0)>0){ mpfr_div(Z0,x0,y0,MPFR_RNDD); mpfr_div(Z1,x1,y1,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_div(Z0,x1,y0,MPFR_RNDD); mpfr_div(Z1,x0,y1,MPFR_RNDU); }
    else                   { libis_rset_nan(Z0); libis_rset_nan(Z1); } // The divisor contains zero.
  }else{
    if     (libis_rget_sgn(y0)>0){ mpfr_div(Z0,x0,y0,MPFR_RNDD); mpfr_div(Z1,x1,y0,MPFR_RNDU); }
    else if(libis_rget_sgn(y1)<0){ mpfr_div(Z0,x1,y1,MPFR_RNDD); mpfr_div(Z1,x0,y1,MPFR_RNDU); }
    else                   { libis_rset_nan(Z0); libis_rset_nan(Z1); } // The divisor contains zero.
  }
  libis_irset_r(z0,z1,Z0,Z1);
  RF(Z0); RF(Z1);
}

/**
 @if en
 @brief Quotient `x / y`. A divisor interval containing zero gives NaN at both endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_irdiv_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irdiv_rr()
 @else
 @brief 商 `x / y`。除数区間が零を含む場合は両端とも NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_irdiv_rd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irdiv_rr()
 @endif
 */
void libis_irdiv_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,y0,y1);
  libis_irdiv_rr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. A divisor interval containing zero gives NaN at both endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_irdiv_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irdiv_rr()
 @else
 @brief 商 `x / y`。除数区間が零を含む場合は両端とも NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_irdiv_dr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irset_d(), libis_irdiv_rr()
 @endif
 */
void libis_irdiv_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,x0,x1);
  libis_irdiv_rr(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

///////////////////////////////////

/**
 @if en
 @brief Select interval x if `mid(x) >= mid(y)`, otherwise select y. Compare midpoints, not separate endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irmax2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr(), libis_irset_r()
 @else
 @brief 中点を比較し、`mid(x) >= mid(y)` なら区間 x、それ以外なら区間 y を選ぶ。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmax2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr(), libis_irset_r()
 @endif
 */
void libis_irmax2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  if(libis_ge_irr(x0,x1,y0,y1)){ libis_irset_r(z0,z1,x0,x1); }
  else                   { libis_irset_r(z0,z1,y0,y1); }
}

/**
 @if en
 @brief Select interval x if `mid(x) <= mid(y)`, otherwise select y. Compare midpoints, not separate endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irmin2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr(), libis_irset_r()
 @else
 @brief 中点を比較し、`mid(x) <= mid(y)` なら区間 x、それ以外なら区間 y を選ぶ。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmin2_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr(), libis_irset_r()
 @endif
 */
void libis_irmin2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  if(libis_le_irr(x0,x1,y0,y1)){ libis_irset_r(z0,z1,x0,x1); }
  else                   { libis_irset_r(z0,z1,y0,y1); }
}

///////////////////////////////////

/**
 @if en
 @brief Expand bounds by y.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y Nonnegative amount to subtract from the lower endpoint and add to the upper endpoint.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU.
 @code{.c}
 libis_iradd_pm_rr(z0, z1, x0, x1, y);
 @endcode
 @see mpfr_sub(), mpfr_add()
 @else
 @brief y による両端の拡張。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y 下端から引き、上端に加える非負の値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。
 @code{.c}
 libis_iradd_pm_rr(z0, z1, x0, x1, y);
 @endcode
 @see mpfr_sub(), mpfr_add()
 @endif
 */
void libis_iradd_pm_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y)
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
 libis_iradd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irmul_rr(), libis_iradd_rr()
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
 libis_iradd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irmul_rr(), libis_iradd_rr()
 @endif
 */
void libis_iradd_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irmul_rr(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_iradd_rr(z0,z1,z0,z1,a0,a1); // z=z+x*y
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
 libis_iradd_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irmul_rr_ws(), libis_iradd_rr()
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
 libis_iradd_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irmul_rr_ws(), libis_iradd_rr()
 @endif
 */
void libis_iradd_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<6){ ERROR_EXIT("Error `n_rws=%d<6' in libis_iradd_mul_rr_ws().\n",n_rws); }
  libis_irmul_rr_ws(rws[0],rws[1],x0,x1,y0,y1,n_rws-2,rws+2); // a=x*y
  libis_iradd_rr(z0,z1,z0,z1,rws[0],rws[1]); // z=z+x*y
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
 libis_irsub_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irmul_rr(), libis_irsub_rr()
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
 libis_irsub_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_rget_prec(), libis_irmul_rr(), libis_irsub_rr()
 @endif
 */
void libis_irsub_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int p0,p1,prec;
  rmulti *a0=NULL,*a1=NULL;
  p0=libis_rget_prec(z0); p1=libis_rget_prec(z1); prec=MAX2(p0,p1);
  RA(a0,prec); RA(a1,prec);
  libis_irmul_rr(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_irsub_rr(z0,z1,z0,z1,a0,a1); // z=z-x*y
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
 libis_irsub_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irmul_rr_ws(), libis_irsub_rr_ws()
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
 libis_irsub_mul_rr_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irmul_rr_ws(), libis_irsub_rr_ws()
 @endif
 */
void libis_irsub_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<6){ ERROR_EXIT("Error `n_rws=%d<6' in libis_irsub_mul_rr_ws().\n",n_rws); }
  libis_irmul_rr_ws(rws[0],rws[1],x0,x1,y0,y1,n_rws-2,rws+2); // a=x*y
  libis_irsub_rr_ws(z0,z1,z0,z1,rws[0],rws[1],n_rws-2,rws+2); // z=z-x*y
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
 libis_irabs_sub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irabs_r()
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
 libis_irabs_sub_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irabs_r()
 @endif
 */
void libis_irabs_sub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  libis_irsub_rr(z0,z1,x0,x1,y0,y1);
  libis_irabs_r(z0,z1,z0,z1);
}

/**
 @if en
 @brief Enclose the integer power of an interval, including zero for an even positive power across zero.
 @param[out] y0 Lower bound rounded down at its own precision.
 @param[out] y1 Upper bound rounded up at its own precision.
 @param[in] x0 Lower input endpoint.
 @param[in] x1 Upper input endpoint.
 @param[in] n Signed exponent. Zero gives [1,1] for a valid base.
 @details All objects are borrowed. The two outputs must differ but may alias inputs.
 Reversed bounds, NaNs or negative powers of intervals containing zero give two NaNs. Evaluate negative powers directly to avoid underflow in the reciprocal denominator. No return status.
 @see mpfr_pow_ui(), mpfr_pow_si(), Moore et al., Introduction to Interval Analysis, samples/c/interval.c
 @code{.c}
 libis_irpow_ri(y0, y1, x0, x1, n);
 @endcode
 @else
 @brief 整数べき乗 [y0,y1]=[x0,x1]^n。出力は入力と共用可。上下限は別変数とする。
 @details 逆順や NaN の入力、またはゼロを含む区間の負のべきでは両端を NaN とする。逆数の分母でのアンダーフローを避けるため、負のべきは直接計算する。全変数は呼出側所有。戻り値なし。
 @param[out] y0 自身の精度で下向きに丸める下限。
 @param[out] y1 自身の精度で上向きに丸める上限。
 @param[in] x0 入力下限。
 @param[in] x1 入力上限。
 @param[in] n 整数指数。正常な区間の 0 乗は [1,1]。
 @see mpfr_pow_ui(), mpfr_pow_si(), Moore et al., Introduction to Interval Analysis, samples/c/interval.c
 @code{.c}
 libis_irpow_ri(y0, y1, x0, x1, n);
 @endcode
 @endif
 */
void libis_irpow_ri(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int n)
{
  int p0=libis_rget_prec(y0),p1=libis_rget_prec(y1),prec=MAX2(p0,p1);
  unsigned long power=n<0 ? 0UL-(unsigned long)n : (unsigned long)n;
  rmulti *lo=NULL,*hi=NULL,*tmp=NULL;
  RA(lo,prec); RA(hi,prec); RA(tmp,prec);
  /* Both endpoints must be read before either output is written. */
  if(mpfr_nan_p(x0) || mpfr_nan_p(x1) || mpfr_greater_p(x0,x1)){
    libis_rset_nan(lo); libis_rset_nan(hi);
  }else if(n<0){
    if(mpfr_sgn(x0)<=0 && mpfr_sgn(x1)>=0){
      libis_rset_nan(lo); libis_rset_nan(hi);
    }else if(power%2==0 && mpfr_sgn(x1)<0){
      /* A negative even power increases on the negative half-line. */
      mpfr_pow_si(lo,x0,n,MPFR_RNDD);
      mpfr_pow_si(hi,x1,n,MPFR_RNDU);
    }else{
      mpfr_pow_si(lo,x1,n,MPFR_RNDD);
      mpfr_pow_si(hi,x0,n,MPFR_RNDU);
    }
  }else if(power==0 || power%2 || libis_rget_sgn(x0)>0){
    mpfr_pow_ui(lo,x0,power,MPFR_RNDD);
    mpfr_pow_ui(hi,x1,power,MPFR_RNDU);
  }else if(libis_rget_sgn(x1)<0){
    mpfr_pow_ui(lo,x1,power,MPFR_RNDD);
    mpfr_pow_ui(hi,x0,power,MPFR_RNDU);
  }else{
    libis_rset_zero(lo);
    mpfr_pow_ui(hi,x0,power,MPFR_RNDU);
    mpfr_pow_ui(tmp,x1,power,MPFR_RNDU);
    if(mpfr_greater_p(tmp,hi)){ mpfr_set(hi,tmp,MPFR_RNDU); }
  }
  libis_irset_r(y0,y1,lo,hi);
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
 @return 1 for containment including boundary contact, 0 otherwise.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_ir_in_ir(y0, y1, x0, x1);
 @endcode
 @see libis_le_rr()
 @else
 @brief Y が X に含まれるかの判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 境界を含めて収まれば 1、それ以外は 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_ir_in_ir(y0, y1, x0, x1);
 @endcode
 @see libis_le_rr()
 @endif
 */
int libis_ir_in_ir(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1)
{
  return (libis_le_rr(x0,y0) && libis_le_rr(y1,x1));
}

/**
 @if en
 @brief Test containment in the symmetric bounds of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x Input value.
 @return 1 for containment including boundary contact, 0 otherwise.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_ir_in_irpm(y0, y1, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irpm(), libis_le_rr(), libis_rmfree()
 @else
 @brief x の対称区間への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x 入力値。
 @return 境界を含めて収まれば 1、それ以外は 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_ir_in_irpm(y0, y1, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_irpm(), libis_le_rr(), libis_rmfree()
 @endif
 */
int libis_ir_in_irpm(rmulti *y0, rmulti *y1, rmulti *x)
{
  int value;
  rmulti *z0=NULL,*z1=NULL;
  z0=libis_rallocate_prec(libis_rget_prec(x)); z1=libis_rallocate_prec(libis_rget_prec(x));
  libis_irpm(z0,z1,x);
  value=(libis_le_rr(z0,y0) && libis_le_rr(y1,z1));
  z0=libis_rmfree(z0); z1=libis_rmfree(z1);
  return value;
}

/** @} */


//////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Compare interval operands via libis_cmp_rr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_cmp_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_cmp_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_cmp_irr(rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1)
{
  int px=libis_irget_prec(x0,x1),py=libis_irget_prec(y0,y1);
  int p=MAX2(px,py),value;
  rmulti *mx=NULL,*my=NULL;
  RA(mx,p); RA(my,p);
  libis_irmid_r(mx,x0,x1);
  libis_irmid_r(my,y0,y1);
  value=libis_cmp_rr(mx,my);
  RF(mx); RF(my);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_cmp_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_cmp_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_cmp_ird(rmulti *x0, rmulti *x1, double y0, double y1)
{
  int value;
  rmulti *a0=NULL,*a1=NULL;
  RA(a0,DBL_MANT_DIG); RA(a1,DBL_MANT_DIG);
  libis_irset_d(a0,a1,y0,y1);
  value=libis_cmp_irr(x0,x1,a0,a1);
  RF(a0); RF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_cmp_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_cmp_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_cmp_idr(double x0, double x1, rmulti *y0, rmulti *y1)
{
  int value;
  rmulti *a0=NULL,*a1=NULL;
  RA(a0,DBL_MANT_DIG); RA(a1,DBL_MANT_DIG);
  libis_irset_d(a0,a1,x0,x1);
  value=libis_cmp_irr(a0,a1,y0,y1);
  RF(a0); RF(a1);
  return value;
}

/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_eq_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_eq_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_eq_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_ne_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_ne_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_ne_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_gt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_gt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_gt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_ge_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_ge_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_ge_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_lt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_lt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_lt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_irr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @else
 @brief libis_cmp_irr() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_irr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irr()
 @endif
 */
int libis_le_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_irr(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_ird().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @else
 @brief libis_cmp_ird() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_ird(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_ird()
 @endif
 */
int libis_le_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_ird(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_idr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @else
 @brief libis_cmp_idr() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_idr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idr()
 @endif
 */
int libis_le_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_idr(x0,x1,y0,y1)<=0); }

/** @} */

//////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
 @brief
 */
/** @} */


//EOF
