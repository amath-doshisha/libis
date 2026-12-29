/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include <float.h>
#include<inttypes.h>
#include<stdio.h>
#include<stdlib.h>
#include<mpfr.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_irmulti.h"
#include"is_cmulti.h"
#include"is_icmulti.h"
#include"is_strings.h"
#include"mt19937ar.h"

#include "libis_storage.h"

/**
 @file  rmulti.c
 @brief 多倍長精度実数型rmultiに関する関数の定義
 */

////////////////////////////////////////////////////////////

/*
 マクロ
 */

#define RAp(X,Y) ((X)=libis_rallocate_prec(libis_rget_prec(Y)))
#define RF(X) ((X)=libis_rmfree(X))

////////////////////////////////////////////////////////////

/*
 大域変数
 */

/**
 @brief rmulti型の丸めモードの状態を表す変数(ユーザが直接アクセスしてはならない).
 */
mpfr_rnd_t __default_round_mode=MPFR_RNDN;


////////////////////////////////////////////////////////////

/** @name rmulti型の精度の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Set the default MPFR precision for subsequent allocations.
 @param[in] prec Valid MPFR precision in bits. Existing values are unchanged.
 No return value or rounding. See mpfr_set_default_prec and samples/c/solve.c.
 @code{.c}
 libis_set_default_prec(prec);
 @endcode
 @else
 @brief 以降の確保に使う MPFR の既定精度を設定する。
 @param[in] prec MPFR で有効な仮数のビット数。
 @details 既存の値の精度は変わらない。戻り値・丸めなし。
 @see mpfr_set_default_prec, samples/c/solve.c
 @code{.c}
 libis_set_default_prec(prec);
 @endcode
 @endif
 */
void libis_set_default_prec(int prec)
{
  mpfr_set_default_prec(prec);
}

/**
 @if en
 @brief Read the MPFR precision used by future default allocations.
 @return Significand length in bits, converted to int. No rounding or allocation.
 @see mpfr_get_default_prec and test/numerical/manual.c.
 @code{.c}
 int result = libis_get_default_prec();
 @endcode
 @else
 @brief 今後の既定精度での確保に使われる仮数のビット数を取得する。
 @return MPFR の既定精度を int に変換した値。丸め・確保なし。
 @see mpfr_get_default_prec, test/numerical/manual.c
 @code{.c}
 int result = libis_get_default_prec();
 @endcode
 @endif
 */
int libis_get_default_prec(void)
{
  return (int)mpfr_get_default_prec();
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型の丸めに関する関数 */
/** @{ */

/**
 @if en
 @brief Select the library rounding mode for subsequent scalar calls.
 @param[in] mode Valid MPFR mode, such as MPFR_RNDD or MPFR_RNDU.
 No validation or return status. Shared state, save and restore around a calculation.
 @see MPFR rounding modes and test/numerical/manual.c.
 @code{.c}
 libis_set_round_mode(mode);
 @endcode
 @else
 @brief 以降のスカラー演算に使う共有の丸めモードを設定する。
 @param[in] mode MPFR_RNDD、MPFR_RNDU などの有効な MPFR 丸めモード。
 @details 入力検査と戻り値はない。一時的に変更する場合は元の値を保存し、計算後に戻す。
 @see libis_get_round_mode(), test/numerical/manual.c
 @code{.c}
 libis_set_round_mode(mode);
 @endcode
 @endif
 */
void libis_set_round_mode(mpfr_rnd_t mode)
{
  __default_round_mode=mode;
}

/**
 @if en
 @brief Read the shared scalar rounding mode.
 @return Current MPFR mode, initially MPFR_RNDN. No rounding or allocation.
 @see libis_set_round_mode(), MPFR rounding modes and test/numerical/manual.c.
 @code{.c}
 mpfr_rnd_t result = libis_get_round_mode();
 @endcode
 @else
 @brief スカラー演算に使う共有の丸めモードを取得する。
 @return 現在の MPFR 丸めモード。初期値は MPFR_RNDN。丸め・確保なし。
 @see libis_set_round_mode(), test/numerical/manual.c
 @code{.c}
 mpfr_rnd_t result = libis_get_round_mode();
 @endcode
 @endif
 */
mpfr_rnd_t libis_get_round_mode(void)
{
  return __default_round_mode;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name rmulti型の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate a real initialized to NaN at the default precision.
 @return Owned value. Release once with libis_rmfree().
 @details No arguments. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = libis_rallocate();
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 既定精度で実数を確保し NaN で初期化する。
 @return 呼出側所有。libis_rmfree() で一度だけ解放する。
 @details 引数なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = libis_rallocate();
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti *libis_rallocate(void)
{
  rmulti *x=libis_try_real(mpfr_get_default_prec(),NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a real initialized to NaN.
 @param[in] prec Valid MPFR significand length in bits.
 @return A fresh owned scalar. Release once with libis_rmfree().
 No rounding occurs. A failed library allocation invokes LIBIS_FAIL.
 @see MPFR manual, Initialization Functions. Example in samples/c/precision.c.
 @code{.c}
 rmulti * result = libis_rallocate_prec(prec);
 @endcode
 @else
 @brief 精度を指定しての新規生成。実数を NaN で初期化する。
 @param[in] prec MPFR で有効な仮数の精度（ビット数）。
 @return 呼出側が所有する実数へのポインタ。libis_rmfree() で一度だけ解放する。
 @details 丸めなし。確保に失敗すると LIBIS_FAIL を呼ぶ。
 @see MPFR の Initialization Functions、samples/c/precision.c
 @code{.c}
 rmulti * result = libis_rallocate_prec(prec);
 @endcode
 @endif
 */
rmulti *libis_rallocate_prec(int prec)
{
  rmulti *x=libis_try_real(prec,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a copy of y at its original precision.
 @param[in] y Operand y.
 @return Owned value. Release once with libis_rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = libis_rallocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief y と同じ精度で複製を確保する。
 @param[in] y 被演算数 y。
 @return 呼出側所有。libis_rmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = libis_rallocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti *libis_rallocate_clone(rmulti *y)
{
  if(!y) LIBIS_FAIL();
  rmulti *x=libis_try_real(mpfr_get_default_prec(),y);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release an owned real and its significand.
 @param[in] x An owned allocation or NULL. All aliases become invalid.
 @return NULL, including for a null input. No rounding occurs.
 @see libis_rallocate_prec(), samples/c/precision.c and MPFR mpfr_clear.
 @code{.c}
 rmulti * result = libis_rmfree(x);
 @endcode
 @else
 @brief 実数とその仮数の記憶領域を解放する。
 @param[in] x 呼出側が所有する実数へのポインタまたは NULL。解放後は別名の参照も無効になる。
 @return 入力が NULL の場合も含め、常に NULL を返す。丸めなし。
 @see libis_rallocate_prec(), samples/c/precision.c, MPFR の mpfr_clear
 @code{.c}
 rmulti * result = libis_rmfree(x);
 @endcode
 @endif
 */
rmulti *libis_rmfree(rmulti *x)
{
  if(x==NULL){ return NULL; }
  mpfr_clear(x);
  free(x);
  x=NULL;
  return x;
}


/**
 @if en
 @brief Change precision while rounding the value.
 @param[in,out] x Value to update.
 @param[in] prec Valid significand precision in bits.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Rounding: libis_get_round_mode().
 @code{.c}
 libis_rround(x, prec);
 @endcode
 @see mpfr_prec_round(), libis_get_round_mode()
 @else
 @brief 丸めを伴う精度変更。
 @param[in,out] x 更新対象。
 @param[in] prec 有効な仮数精度（ビット）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 丸めは libis_get_round_mode()。
 @code{.c}
 libis_rround(x, prec);
 @endcode
 @see mpfr_prec_round(), libis_get_round_mode()
 @endif
 */
void libis_rround(rmulti *x, int prec)
{
  mpfr_prec_round(x,prec,libis_get_round_mode());
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rclone_r(y, x);
 @endcode
 @see libis_rround(), libis_rget_prec(), mpfr_set(), libis_get_round_mode()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rclone_r(y, x);
 @endcode
 @see libis_rround(), libis_rget_prec(), mpfr_set(), libis_get_round_mode()
 @endif
 */
void libis_rclone_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  if(y==x){ return; }
  libis_rround(y,libis_rget_prec(x));
  mpfr_set(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief Exchange operands.
 @param[in,out] x Value to update.
 @param[in,out] y Value to update.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rswap(x, y);
 @endcode
 @see mpfr_swap()
 @else
 @brief 値の交換。
 @param[in,out] x 更新対象。
 @param[in,out] y 更新対象。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rswap(x, y);
 @endcode
 @see mpfr_swap()
 @endif
 */
void libis_rswap(rmulti *x, rmulti *y)
{
  NULL_EXC2(x,y);
  mpfr_swap(x,y);
}

/**
 @if en
 @brief Allocate a scalar `2^(-prec)`.
 @param[in] prec Valid significand precision in bits.
 @return Owned value. Release once with libis_rmfree().
 @details Arguments are passed by value.
 @code{.c}
 rmulti * result = libis_rmepsilon(prec);
 @endcode
 @see libis_rallocate_prec(), libis_rset_one(), libis_rdiv_2exp()
 @else
 @brief スカラーの確保 `2^(-prec)`。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。libis_rmfree() で一度だけ解放する。
 @details 引数は値渡し。
 @code{.c}
 rmulti * result = libis_rmepsilon(prec);
 @endcode
 @see libis_rallocate_prec(), libis_rset_one(), libis_rdiv_2exp()
 @endif
 */
rmulti *libis_rmepsilon(int prec)
{
  rmulti *eps=NULL;
  eps=libis_rallocate_prec(prec);  // allocate
  libis_rset_one(eps);             // eps=1
  libis_rdiv_2exp(eps,eps,prec);   // eps=1/2^n
  return eps;
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief Read the precision of an existing value.
 @param[in] x Borrowed initialized real. NULL invokes the error handler.
 @return Significand bits as int. No rounding or allocation.
 @see mpfr_get_prec and test/numerical/manual.c.
 @code{.c}
 int result = libis_rget_prec(x);
 @endcode
 @else
 @brief 実数の仮数精度をビット数で取得する。
 @param[in] x 初期化済みの実数。
 @return 仮数のビット数（int）。
 x の所有権は変わらない。NULL はエラー。丸めなし。mpfr_get_prec と test/numerical/manual.c 参照。
 @code{.c}
 int result = libis_rget_prec(x);
 @endcode
 @endif
 */
int libis_rget_prec(rmulti *x)
{
  NULL_EXC1(x);
  return (int)mpfr_get_prec(x);
}

/**
 @if en
 @brief Binary exponent, clamped to int. Zero and nonfinite inputs give zero.
 @param[in] x Input value.
 @return Binary exponent (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rget_exp(x);
 @endcode
 @see mpfr_get_exp()
 @else
 @brief 二進指数を int の範囲に制限して返す。零と非有限値では零。
 @param[in] x 入力値。
 @return 二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rget_exp(x);
 @endcode
 @see mpfr_get_exp()
 @endif
 */
int libis_rget_exp(rmulti *x)
{
  NULL_EXC1(x);
  if(!mpfr_regular_p(x)) return 0;
  mpfr_exp_t exponent=mpfr_get_exp(x);
  if(exponent>INT_MAX) return INT_MAX;
  if(exponent<INT_MIN) return INT_MIN;
  return (int)exponent;
}

/**
 @if en
 @brief Sign.
 @param[in] x Input value.
 @return Sign (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rget_sgn(x);
 @endcode
 @see rmulti.c
 @else
 @brief 符号。
 @param[in] x 入力値。
 @return 符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rget_sgn(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_rget_sgn(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_sgn(x);
}

/**
 @if en
 @brief Sign with zero mapped to +1.
 @param[in] x Input value.
 @return Sign with zero mapped to +1 (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rget_sgn_not0(x);
 @endcode
 @see libis_rget_sgn()
 @else
 @brief ゼロを +1 とする符号。
 @param[in] x 入力値。
 @return ゼロを +1 とする符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rget_sgn_not0(x);
 @endcode
 @see libis_rget_sgn()
 @endif
 */
int libis_rget_sgn_not0(rmulti *x)
{
  NULL_EXC1(x);
  return (libis_rget_sgn(x)>=0)?1:-1;
}

/**
 @if en
 @brief Limb count for the significand.
 @param[in] x Input value.
 @return Limb count for the significand (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rget_limb_count(x);
 @endcode
 @see rmulti.c
 @else
 @brief 仮数の格納に必要なリム数。
 @param[in] x 入力値。
 @return 仮数の格納に必要なリム数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rget_limb_count(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_rget_limb_count(rmulti *x)
{
  int k=0;
  NULL_EXC1(x);
  k=(int)(x->_mpfr_prec/GMP_NUMB_BITS);
  if(x->_mpfr_prec % GMP_NUMB_BITS){ k++; }
  return k;
}

/**
 @if en
 @brief Significant bit length excluding trailing zeros.
 @param[in] x Input value.
 @return Significant bit length excluding trailing zeros (int), or 0 for zero and nonfinite inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_rget_significand_bits(x);
 @endcode
 @see mpfr_min_prec()
 @else
 @brief 末尾のゼロを除く仮数ビット長。
 @param[in] x 入力値。
 @return 末尾のゼロを除く仮数ビット長（int）。ゼロと非有限値には 0 を返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_rget_significand_bits(x);
 @endcode
 @see mpfr_min_prec()
 @endif
 */
int libis_rget_significand_bits(rmulti *x)
{
  NULL_EXC1(x);
  if(!mpfr_regular_p(x)) return 0;
  mpfr_prec_t bits=mpfr_min_prec(x);
  if(bits>INT_MAX) LIBIS_FAIL();
  return (int)bits;
}

/** @} */



/////////////////////////////////////////////////////

/** @name rmulti型の数種の判定に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `mpfr_nan_p(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_nan(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_nan_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_nan(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_ris_nan(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_nan_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `mpfr_inf_p(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_inf(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_inf_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_inf(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_ris_inf(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_inf_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `mpfr_number_p(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_finite(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_number_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_finite(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_ris_finite(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_number_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `mpfr_number_p(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_number(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_number_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_number(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_ris_number(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_number_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `mpfr_zero_p(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_ris_zero(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_zero_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_ris_zero(x);
 @endcode
 @see rmulti.c
 @endif
 */
int libis_ris_zero(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_zero_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `(!libis_ris_nan(x)&&libis_rget_sgn(x)>0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_positive(x);
 @endcode
 @see libis_ris_nan(), libis_rget_sgn()
 @else
 @brief 条件判定 `(!libis_ris_nan(x)&&libis_rget_sgn(x)>0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_positive(x);
 @endcode
 @see libis_ris_nan(), libis_rget_sgn()
 @endif
 */
int libis_ris_positive(rmulti *x)
{
  NULL_EXC1(x);
  return (!libis_ris_nan(x) && libis_rget_sgn(x)>0);
}

/**
 @if en
 @brief Evaluate the predicate `(!libis_ris_nan(x)&&libis_rget_sgn(x)<0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_negative(x);
 @endcode
 @see libis_ris_nan(), libis_rget_sgn()
 @else
 @brief 条件判定 `(!libis_ris_nan(x)&&libis_rget_sgn(x)<0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_negative(x);
 @endcode
 @see libis_ris_nan(), libis_rget_sgn()
 @endif
 */
int libis_ris_negative(rmulti *x)
{
  NULL_EXC1(x);
  return (!libis_ris_nan(x) && libis_rget_sgn(x)<0);
}

/**
 @if en
 @brief Test whether x is a finite integer.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_ris_integer(x);
 @endcode
 @see mpfr_integer_p()
 @else
 @brief 有限の整数か判定。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_ris_integer(x);
 @endcode
 @see mpfr_integer_p()
 @endif
 */
int libis_ris_integer(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_integer_p(x) != 0;
}

/** @} */
/////////////////////////////////////////////////////////////

/** @name rmulti型の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print a formatted real.
 @param[in] x Input value.
 @param[in] name Display label.
 @param[in] f One conversion character, optionally preceded by an MPFR rounding letter. Invalid codes select g.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rprint(x, name, f, digits);
 @endcode
 @see mpfr_printf()
 @else
 @brief 書式を指定した実数の表示。
 @param[in] x 入力値。
 @param[in] name 表示名。
 @param[in] f 変換文字の前に MPFR の丸め指定を付けてもよい。無効な場合は g。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rprint(x, name, f, digits);
 @endcode
 @see mpfr_printf()
 @endif
 */
void libis_rprint(rmulti *x, const char *name, const char *f, int digits)
{
  char format[128];
  NULL_EXC2(x,f);
  const char *code=f;
  if(code[0] && code[1] && strchr("UDNZYA",code[0])) code++;
  if(!code[0] || code[1] || !strchr("aAbBeEfFgG",code[0])) f="g";
  if(digits<0) digits=6;
  LIBIS_FORMAT(format,"%%.%dR%s\n",digits,f);
  if(name!=NULL){ printf("%s",name); }
  mpfr_printf(format,x);
}

/**
 @if en
 @brief Print the internal representation.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rput(x);
 @endcode
 @see mpfr_regular_p(), libis_rget_prec(), libis_rget_sgn(), mpfr_custom_get_size(), libis_rget_exp()
 @else
 @brief 内部表現の表示。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rput(x);
 @endcode
 @see mpfr_regular_p(), libis_rget_prec(), libis_rget_sgn(), mpfr_custom_get_size(), libis_rget_exp()
 @endif
 */
void libis_rput(rmulti *x)
{
  int i,k;
  NULL_EXC1(x);
  if(!mpfr_regular_p(x)){
    printf("prec=%4d, sgn=%+d, exp=n/a, digits=n/a\n",libis_rget_prec(x),libis_rget_sgn(x));
    return;
  }
  k=(int)(mpfr_custom_get_size(libis_rget_prec(x))*8/GMP_LIMB_BITS);
  printf("prec=%4d, sgn=%+d, exp=%4d, digits=",libis_rget_prec(x),libis_rget_sgn(x),libis_rget_exp(x));
  for(i=k-1; i>=0; i--){ printf("%016jx ",(uintmax_t)x->_mpfr_d[i]); }
  printf("\n");
}

/**
 @if en
 @brief Print value and storage diagnostics.
 @param[in] x Input value.
 @param[in] name Display label.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rput_info(x, name);
 @endcode
 @see mpfr_printf(), mpfr_regular_p(), libis_rget_limb_count()
 @else
 @brief 値と格納形式の表示。
 @param[in] x 入力値。
 @param[in] name 表示名。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rput_info(x, name);
 @endcode
 @see mpfr_printf(), mpfr_regular_p(), libis_rget_limb_count()
 @endif
 */
void libis_rput_info(rmulti *x, char *name)
{
  int i,k;
  NULL_EXC2(x,name);
  printf("GMP_NUMB_BITS=%d bits\n",GMP_NUMB_BITS);
  mpfr_printf("%s=%.50Re\n",name,x);
  printf("%s->prec=%jd bits (%zu bytes)\n",name,(intmax_t)x->_mpfr_prec,sizeof(mpfr_prec_t));
  printf("%s->sign=%d (%zu bytes)\n",name,x->_mpfr_sign,sizeof(mpfr_sign_t));
  if(!mpfr_regular_p(x)){
    printf("%s->exp=n/a, digits=n/a\n",name);
    return;
  }
  printf("%s->exp=%jd (%zu bytes)\n",name,(intmax_t)x->_mpfr_exp,sizeof(mpfr_exp_t));
  printf("%s->size=%d\n",name,(k=libis_rget_limb_count(x)));
  for(i=0; i<k; i++){
    printf("%s->d[%d]=%16jx (%zu bytes)\n",name,i,(uintmax_t)x->_mpfr_d[i],sizeof(mp_limb_t));
  }
}

/**
 @if en
 @brief Write a binary scalar record.
 @param[in] x Input value.
 @param[in] fid Open binary stream retained by caller.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rbin_save(x, fid);
 @endcode
 @see libis_real_write()
 @else
 @brief スカラーのバイナリ保存。
 @param[in] x 入力値。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rbin_save(x, fid);
 @endcode
 @see libis_real_write()
 @endif
 */
void libis_rbin_save(rmulti *x, FILE *fid)
{
  if(libis_real_write(fid,x)) LIBIS_FAIL();
}

/**
 @if en
 @brief Read a binary scalar record.
 @param[in] fid Open binary stream retained by caller.
 @return Owned value. Release once with libis_rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = libis_rbin_load(fid);
 @endcode
 @see libis_real_read()
 @else
 @brief スカラーのバイナリ読込。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @return 呼出側所有。libis_rmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = libis_rbin_load(fid);
 @endcode
 @see libis_real_read()
 @endif
 */
rmulti *libis_rbin_load(FILE *fid)
{
  rmulti *x;
  if(libis_real_read(fid,&x)) LIBIS_FAIL();
  return x;
}

/* Consume complete blocks before growing storage. A header alone must not
 * cause a large allocation. This also works on pipes and concatenated records.
 * Special values have unused limbs, but all must still be present. */
static int read_significand(FILE *stream, size_t count, unsigned pad,
                            int special, mp_limb_t **out)
{
  mp_limb_t block[256], *digits=NULL;
  size_t capacity=0, used=0;
  *out=NULL;
  while(used<count){
    size_t n=count-used;
    if(n>sizeof block/sizeof *block) n=sizeof block/sizeof *block;
    if(fread(block,sizeof *block,n,stream)!=n || ferror(stream)) goto fail;
    if(!special){
      if(!used && (block[0]&(((mp_limb_t)1<<pad)-1))) goto fail;
      if(used+n==count && (block[n-1]>>(GMP_NUMB_BITS-1))!=1) goto fail;
#if GMP_NAIL_BITS
      for(size_t i=0;i<n;i++) if(block[i]>GMP_NUMB_MASK) goto fail;
#endif
      if(used+n>capacity){
        capacity=capacity==0 ? n : (capacity>count/2 ? count : 2*capacity);
        mp_limb_t *next=realloc(digits,capacity*sizeof *digits);
        if(!next) goto fail;
        digits=next;
      }
      memcpy(digits+used,block,n*sizeof *block);
    }
    used+=n;
  }
  *out=digits;
  return 0;
fail:
  free(digits);
  return 1;
}

/**
 @if en
 @brief Read and validate a real record.
 @param[in] stream Binary input stream.
 @param[out] out Result storage.
 @return 0 on success, 1 on failure. Release a successful result with libis_rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_real_read(stream, out);
 @endcode
 @see mpfr_get_emin_min(), mpfr_get_emax_max(), mpfr_init2()
 @else
 @brief 実数レコードの読込と検査。
 @param[in] stream バイナリ入力ストリーム。
 @param[out] out 結果の格納先。
 @return 成功時 0、失敗時 1。成功時の出力は libis_rmfree() で解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_real_read(stream, out);
 @endcode
 @see mpfr_get_emin_min(), mpfr_get_emax_max(), mpfr_init2()
 @endif
 */
int libis_real_read(FILE *stream, rmulti **out)
{
  mpfr_prec_t p;
  mpfr_sign_t sign;
  mpfr_exp_t exponent;
  if(!out) return 1;
  *out=NULL;
  if(!stream || ferror(stream) || fread(&p,sizeof p,1,stream)!=1 ||
     p<MPFR_PREC_MIN || p>MPFR_PREC_MAX || p>INT_MAX ||
     fread(&sign,sizeof sign,1,stream)!=1 || (sign!=1 && sign!=-1) ||
     fread(&exponent,sizeof exponent,1,stream)!=1 || ferror(stream)) return 1;
  int special=exponent==__MPFR_EXP_ZERO || exponent==__MPFR_EXP_INF ||
              exponent==__MPFR_EXP_NAN;
  if(!special && (exponent<mpfr_get_emin_min() || exponent>mpfr_get_emax_max())) return 1;
  uintmax_t limbs=((uintmax_t)p-1)/GMP_NUMB_BITS+1;
  if(limbs>SIZE_MAX/sizeof(mp_limb_t)) return 1;
  size_t count=(size_t)limbs;
  unsigned pad=GMP_NUMB_BITS-1-(unsigned)((p-1)%GMP_NUMB_BITS);
  mp_limb_t *digits=NULL;
  if(read_significand(stream,count,pad,special,&digits)) return 1;
  rmulti *x=malloc(sizeof *x);
  if(!x){ free(digits); return 1; }
  mpfr_init2(x,p);
  if(special) memset(x->_mpfr_d,0,count*sizeof *x->_mpfr_d);
  else memcpy(x->_mpfr_d,digits,count*sizeof *digits);
  free(digits);
  x->_mpfr_sign=sign;
  x->_mpfr_exp=exponent;
  *out=x;
  return 0;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name rmulti型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Round a decimal value in the current mode or take the midpoint of explicit bounds.
 @param[out] x Result storage.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rset_s(x, s);
 @endcode
 @see libis_rget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irmid_r()
 @else
 @brief 十進数を現在の丸めモードで変換。上下限の指定時は中点を取る。
 @param[out] x 結果の格納先。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rset_s(x, s);
 @endcode
 @see libis_rget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irmid_r()
 @endif
 */
void libis_rset_s(rmulti *x, char *s)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  strings *parts;
  NULL_EXC2(x,s);
  parts=libis_strings_split_complex_interval_parts(s);
  if(libis_strings_at(parts,2)==NULL){
    if(!libis_strings_at(parts,0) || mpfr_set_str(x,libis_strings_at(parts,0),10,libis_get_round_mode())){ libis_rset_nan(x); }
    libis_strings_del(parts);
    return;
  }
  libis_strings_del(parts);
  prec=libis_rget_prec(x);
  a0=libis_callocate_prec(prec);
  a1=libis_callocate_prec(prec);
  libis_icset_s(a0,a1,s);
  libis_irmid_r(x,C_R(a0),C_R(a1));
  libis_cmfree(a0); libis_cmfree(a1);
}

// y=x
/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_r(y, x);
 @endcode
 @see mpfr_set(), libis_get_round_mode()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_r(y, x);
 @endcode
 @see mpfr_set(), libis_get_round_mode()
 @endif
 */
void libis_rset_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  if(y==x){ return; }
  mpfr_set(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief Store a double at the destination precision using libis_get_round_mode().
 @param[out] x Initialized caller-owned scalar. NULL triggers the error handler.
 @param[in] value Double passed by value. No return status.
 @see MPFR mpfr_set_d and samples/c/solve.c.
 @code{.c}
 libis_rset_d(x, value);
 @endcode
 @else
 @brief 倍精度実数を出力先の精度に libis_get_round_mode() で丸めて格納する。
 @param[out] x 呼出側で初期化した実数。NULL の場合はエラーハンドラーを呼ぶ。
 @param[in] value 値渡しの倍精度実数。戻り値なし。
 @see MPFR の mpfr_set_d、samples/c/solve.c
 @code{.c}
 libis_rset_d(x, value);
 @endcode
 @endif
 */
void libis_rset_d(rmulti *x, double value)
{
  NULL_EXC1(x);
  mpfr_set_d(x,value,libis_get_round_mode());
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] value Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_i(x, value);
 @endcode
 @see mpfr_set_si(), libis_get_round_mode()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] value 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_i(x, value);
 @endcode
 @see mpfr_set_si(), libis_get_round_mode()
 @endif
 */
void libis_rset_i(rmulti *x, int value)
{
  NULL_EXC1(x);
  mpfr_set_si(x,value,libis_get_round_mode());
}

/**
 @if en
 @brief Assign signed infinity.
 @param[out] x Result storage.
 @param[in] sgn Sign of infinity.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_inf(x, sgn);
 @endcode
 @see mpfr_set_inf()
 @else
 @brief 符号付き無限大の設定。
 @param[out] x 結果の格納先。
 @param[in] sgn 無限大の符号。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_inf(x, sgn);
 @endcode
 @see mpfr_set_inf()
 @endif
 */
void libis_rset_inf(rmulti *x, int sgn)
{
  NULL_EXC1(x);
  mpfr_set_inf(x,sgn);
}

/**
 @if en
 @brief Assign NaN.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_nan(x);
 @endcode
 @see mpfr_set_nan()
 @else
 @brief NaN の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_nan(x);
 @endcode
 @see mpfr_set_nan()
 @endif
 */
void libis_rset_nan(rmulti *x)
{
  NULL_EXC1(x);
  mpfr_set_nan(x);
}

/**
 @if en
 @brief Assign zero.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_zero(x);
 @endcode
 @see libis_rset_i()
 @else
 @brief ゼロの設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_zero(x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_rset_zero(rmulti *x)
{
  NULL_EXC1(x);
  libis_rset_i(x,0);
}

/**
 @if en
 @brief Assign one.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_one(x);
 @endcode
 @see libis_rset_i()
 @else
 @brief 1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_one(x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_rset_one(rmulti *x)
{
  NULL_EXC1(x);
  libis_rset_i(x,1);
}

/**
 @if en
 @brief Assign −1.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_one_neg(x);
 @endcode
 @see libis_rset_i()
 @else
 @brief −1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_one_neg(x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_rset_one_neg(rmulti *x)
{
  NULL_EXC1(x);
  libis_rset_i(x,-1);
}

/**
 @if en
 @brief Generate a pseudorandom value in [0,1], including both endpoints.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rset_rand(x);
 @endcode
 @see libis_rset_d(), libis_genrand_int32()
 @else
 @brief 両端を含む [0,1] の疑似乱数を生成。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rset_rand(x);
 @endcode
 @see libis_rset_d(), libis_genrand_int32()
 @endif
 */
void libis_rset_rand(rmulti *x)
{
  NULL_EXC1(x);
  /* Scale the 32-bit sample to the closed unit interval. */
  libis_rset_d(x,((double)libis_genrand_int32())/0xffffffff);
}

/** @} */

///////////////////////////////////////////////////////////

/** @name rmulti型の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Convert to double using libis_get_round_mode().
 @param[in] x Initialized borrowed real. NULL triggers the error handler.
 @return Rounded double. Check range and special values before use.
 @see MPFR mpfr_get_d and samples/c/solve.c.
 @code{.c}
 double result = libis_rget_d(x);
 @endcode
 @else
 @brief rmulti型を倍精度型に変換.
 @param[in] x 呼出側所有の実数。NULL はエラー。
 @return libis_get_round_mode() に従い丸めた double。範囲と特殊値に注意。MPFR の mpfr_get_d と samples/c/solve.c 参照。
 @code{.c}
 double result = libis_rget_d(x);
 @endcode
 @endif
 */
double libis_rget_d(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_get_d(x,libis_get_round_mode());
}

/**
 @if en
 @brief Round in the current mode, clamp to int range and map NaN to zero.
 @param[in] x Input value.
 @return Round x in the current mode and clamp to the int range. NaN gives zero.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rget_i(x);
 @endcode
 @see mpfr_get_si(), libis_get_round_mode()
 @else
 @brief 現在の丸めモードで整数化。int の範囲を超えれば端値、NaN は零。
 @param[in] x 入力値。
 @return xを現在の丸めモードで整数化し、int の範囲に制限した値。NaN なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rget_i(x);
 @endcode
 @see mpfr_get_si(), libis_get_round_mode()
 @endif
 */
int libis_rget_i(rmulti *x)
{
  NULL_EXC1(x);
  return libis_int_from_real(x,libis_get_round_mode());
}


/** @} */

/////////////////////////////////////////////////////////////////

/** @name rmulti型の関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief y = -x.
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rneg_r(y,x);
 @endcode
 @see mpfr_neg, libis_get_round_mode()
 @else
 @brief y = -x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rneg_r(y,x);
 @endcode
 @see mpfr_neg, libis_get_round_mode()
 @endif
 */
void libis_rneg_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  mpfr_neg(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rneg_d(y, x);
 @endcode
 @see mpfr_set_d(), libis_get_round_mode()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rneg_d(y, x);
 @endcode
 @see mpfr_set_d(), libis_get_round_mode()
 @endif
 */
void libis_rneg_d(rmulti *y, double x)
{
  NULL_EXC1(y);
  mpfr_set_d(y,-x,libis_get_round_mode());
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rinv_r(y, x);
 @endcode
 @see libis_rdiv_dr()
 @else
 @brief 逆数 `1/x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rinv_r(y, x);
 @endcode
 @see libis_rdiv_dr()
 @endif
 */
void libis_rinv_r(rmulti *y, rmulti *x){
  NULL_EXC2(y,x);
  libis_rdiv_dr(y,1,x);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rinv_d(y, x);
 @endcode
 @see libis_rset_one(), libis_rdiv_rd()
 @else
 @brief 逆数 `1/x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rinv_d(y, x);
 @endcode
 @see libis_rset_one(), libis_rdiv_rd()
 @endif
 */
void libis_rinv_d(rmulti *y, double x)
{
  NULL_EXC1(y);
  libis_rset_one(y);
  libis_rdiv_rd(y,y,x);
}

/**
 @if en
 @brief Evaluate the scalar function `floor(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rfloor_r(y, x);
 @endcode
 @see mpfr_floor()
 @else
 @brief スカラー関数の計算 `floor(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rfloor_r(y, x);
 @endcode
 @see mpfr_floor()
 @endif
 */
void libis_rfloor_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_floor(y,x);
}

/**
 @if en
 @brief Evaluate the scalar function `ceil(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rceil_r(y, x);
 @endcode
 @see mpfr_ceil()
 @else
 @brief スカラー関数の計算 `ceil(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rceil_r(y, x);
 @endcode
 @see mpfr_ceil()
 @endif
 */
void libis_rceil_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_ceil(y,x);
}

/**
 @if en
 @brief Evaluate the scalar function `trunc(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rtrunc_r(y, x);
 @endcode
 @see mpfr_trunc()
 @else
 @brief スカラー関数の計算 `trunc(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rtrunc_r(y, x);
 @endcode
 @see mpfr_trunc()
 @endif
 */
void libis_rtrunc_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_trunc(y,x);
}

/**
 @if en
 @brief y = floor(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rintfloor_r(y,x);
 @endcode
 @see mpfr_rint_floor, libis_get_round_mode()
 @else
 @brief y = floor(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rintfloor_r(y,x);
 @endcode
 @see mpfr_rint_floor, libis_get_round_mode()
 @endif
 */
void libis_rintfloor_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_floor(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = ceil(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rintceil_r(y,x);
 @endcode
 @see mpfr_rint_ceil, libis_get_round_mode()
 @else
 @brief y = ceil(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rintceil_r(y,x);
 @endcode
 @see mpfr_rint_ceil, libis_get_round_mode()
 @endif
 */
void libis_rintceil_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_ceil(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = round(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rintround_r(y,x);
 @endcode
 @see mpfr_rint_round, libis_get_round_mode()
 @else
 @brief y = round(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rintround_r(y,x);
 @endcode
 @see mpfr_rint_round, libis_get_round_mode()
 @endif
 */
void libis_rintround_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_round(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = trunc(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rinttrunc_r(y,x);
 @endcode
 @see mpfr_rint_trunc, libis_get_round_mode()
 @else
 @brief y = trunc(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rinttrunc_r(y,x);
 @endcode
 @see mpfr_rint_trunc, libis_get_round_mode()
 @endif
 */
void libis_rinttrunc_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_trunc(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = abs(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rabs_r(y,x);
 @endcode
 @see mpfr_abs, libis_get_round_mode()
 @else
 @brief y = abs(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rabs_r(y,x);
 @endcode
 @see mpfr_abs, libis_get_round_mode()
 @endif
 */
void libis_rabs_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  mpfr_abs(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief Accumulate the magnitude `y + |x|`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_abs_r(y, x);
 @endcode
 @see libis_rabs_r(), libis_radd_rr()
 @else
 @brief 絶対値の加算 `y + |x|`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_abs_r(y, x);
 @endcode
 @see libis_rabs_r(), libis_radd_rr()
 @endif
 */
void libis_radd_abs_r(rmulti *y, rmulti *x)
{
  rmulti *a=NULL;
  NULL_EXC2(y,x);
  RAp(a,y);
  libis_rabs_r(a,x);   // a=abs(x)
  libis_radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief y = sqrt(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rsqrt_r(y,x);
 @endcode
 @see mpfr_sqrt, libis_get_round_mode()
 @else
 @brief y = sqrt(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rsqrt_r(y,x);
 @endcode
 @see mpfr_sqrt, libis_get_round_mode()
 @endif
 */
void libis_rsqrt_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sqrt(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = exp(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rexp_r(y,x);
 @endcode
 @see mpfr_exp, libis_get_round_mode()
 @else
 @brief y = exp(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rexp_r(y,x);
 @endcode
 @see mpfr_exp, libis_get_round_mode()
 @endif
 */
void libis_rexp_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = 2^x.
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rexp2_r(y,x);
 @endcode
 @see mpfr_exp2, libis_get_round_mode()
 @else
 @brief y = 2^x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rexp2_r(y,x);
 @endcode
 @see mpfr_exp2, libis_get_round_mode()
 @endif
 */
void libis_rexp2_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp2(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = 10^x.
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rexp10_r(y,x);
 @endcode
 @see mpfr_exp10, libis_get_round_mode()
 @else
 @brief y = 10^x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rexp10_r(y,x);
 @endcode
 @see mpfr_exp10, libis_get_round_mode()
 @endif
 */
void libis_rexp10_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp10(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = log(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rlog_r(y,x);
 @endcode
 @see mpfr_log, libis_get_round_mode()
 @else
 @brief y = log(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rlog_r(y,x);
 @endcode
 @see mpfr_log, libis_get_round_mode()
 @endif
 */
void libis_rlog_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rlog_d(y, x);
 @endcode
 @see libis_rset_d(), mpfr_log(), libis_get_round_mode()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rlog_d(y, x);
 @endcode
 @see libis_rset_d(), mpfr_log(), libis_get_round_mode()
 @endif
 */
void libis_rlog_d(rmulti *y, double x)
{
  rmulti *a=NULL;
  NULL_EXC1(y);
  a=libis_rallocate_prec(DBL_MANT_DIG);
  libis_rset_d(a,x);
  mpfr_log(y,a,libis_get_round_mode());
  RF(a);
}
/**
 @if en
 @brief y = log2(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rlog2_r(y,x);
 @endcode
 @see mpfr_log2, libis_get_round_mode()
 @else
 @brief y = log2(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rlog2_r(y,x);
 @endcode
 @see mpfr_log2, libis_get_round_mode()
 @endif
 */
void libis_rlog2_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log2(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = log10(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rlog10_r(y,x);
 @endcode
 @see mpfr_log10, libis_get_round_mode()
 @else
 @brief y = log10(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rlog10_r(y,x);
 @endcode
 @see mpfr_log10, libis_get_round_mode()
 @endif
 */
void libis_rlog10_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log10(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = sin(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rsin_r(y,x);
 @endcode
 @see mpfr_sin, libis_get_round_mode()
 @else
 @brief y = sin(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rsin_r(y,x);
 @endcode
 @see mpfr_sin, libis_get_round_mode()
 @endif
 */
void libis_rsin_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sin(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = cos(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rcos_r(y,x);
 @endcode
 @see mpfr_cos, libis_get_round_mode()
 @else
 @brief y = cos(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rcos_r(y,x);
 @endcode
 @see mpfr_cos, libis_get_round_mode()
 @endif
 */
void libis_rcos_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cos(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = tan(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rtan_r(y,x);
 @endcode
 @see mpfr_tan, libis_get_round_mode()
 @else
 @brief y = tan(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rtan_r(y,x);
 @endcode
 @see mpfr_tan, libis_get_round_mode()
 @endif
 */
void libis_rtan_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_tan(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = sec(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rsec_r(y,x);
 @endcode
 @see mpfr_sec, libis_get_round_mode()
 @else
 @brief y = sec(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rsec_r(y,x);
 @endcode
 @see mpfr_sec, libis_get_round_mode()
 @endif
 */
void libis_rsec_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sec(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = csc(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rcsc_r(y,x);
 @endcode
 @see mpfr_csc, libis_get_round_mode()
 @else
 @brief y = csc(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rcsc_r(y,x);
 @endcode
 @see mpfr_csc, libis_get_round_mode()
 @endif
 */
void libis_rcsc_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_csc(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = cot(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rcot_r(y,x);
 @endcode
 @see mpfr_cot, libis_get_round_mode()
 @else
 @brief y = cot(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rcot_r(y,x);
 @endcode
 @see mpfr_cot, libis_get_round_mode()
 @endif
 */
void libis_rcot_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cot(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = asin(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rasin_r(y,x);
 @endcode
 @see mpfr_asin, libis_get_round_mode()
 @else
 @brief y = asin(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rasin_r(y,x);
 @endcode
 @see mpfr_asin, libis_get_round_mode()
 @endif
 */
void libis_rasin_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_asin(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = acos(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_racos_r(y,x);
 @endcode
 @see mpfr_acos, libis_get_round_mode()
 @else
 @brief y = acos(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_racos_r(y,x);
 @endcode
 @see mpfr_acos, libis_get_round_mode()
 @endif
 */
void libis_racos_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_acos(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = atan(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_ratan_r(y,x);
 @endcode
 @see mpfr_atan, libis_get_round_mode()
 @else
 @brief y = atan(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_ratan_r(y,x);
 @endcode
 @see mpfr_atan, libis_get_round_mode()
 @endif
 */
void libis_ratan_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_atan(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = sinh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rsinh_r(y,x);
 @endcode
 @see mpfr_sinh, libis_get_round_mode()
 @else
 @brief y = sinh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rsinh_r(y,x);
 @endcode
 @see mpfr_sinh, libis_get_round_mode()
 @endif
 */
void libis_rsinh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sinh(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = cosh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rcosh_r(y,x);
 @endcode
 @see mpfr_cosh, libis_get_round_mode()
 @else
 @brief y = cosh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rcosh_r(y,x);
 @endcode
 @see mpfr_cosh, libis_get_round_mode()
 @endif
 */
void libis_rcosh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cosh(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = tanh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rtanh_r(y,x);
 @endcode
 @see mpfr_tanh, libis_get_round_mode()
 @else
 @brief y = tanh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rtanh_r(y,x);
 @endcode
 @see mpfr_tanh, libis_get_round_mode()
 @endif
 */
void libis_rtanh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_tanh(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = asinh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rasinh_r(y,x);
 @endcode
 @see mpfr_asinh, libis_get_round_mode()
 @else
 @brief y = asinh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rasinh_r(y,x);
 @endcode
 @see mpfr_asinh, libis_get_round_mode()
 @endif
 */
void libis_rasinh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_asinh(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = acosh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_racosh_r(y,x);
 @endcode
 @see mpfr_acosh, libis_get_round_mode()
 @else
 @brief y = acosh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_racosh_r(y,x);
 @endcode
 @see mpfr_acosh, libis_get_round_mode()
 @endif
 */
void libis_racosh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_acosh(y,x,libis_get_round_mode());
}

/**
 @if en
 @brief y = atanh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_ratanh_r(y,x);
 @endcode
 @see mpfr_atanh, libis_get_round_mode()
 @else
 @brief y = atanh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_ratanh_r(y,x);
 @endcode
 @see mpfr_atanh, libis_get_round_mode()
 @endif
 */
void libis_ratanh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_atanh(y,x,libis_get_round_mode());
}

/** @} */

/////////////////////////////////////////////////////////////////

/** @name rmulti型の関数 y=f(x,y) */
/** @{ */

/**
 @if en
 @brief z = x + y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_radd_rr(z,x,y);
 @endcode
 @see mpfr_add, libis_get_round_mode()
 @else
 @brief z = x + y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_radd_rr(z,x,y);
 @endcode
 @see mpfr_add, libis_get_round_mode()
 @endif
 */
void libis_radd_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_add(z,x,y,libis_get_round_mode());
}

/* Count bits from the larger exponent to the lowest occupied bit.
 * A zero operand has no exponent and cannot widen this span. */
static int exact_precision(rmulti *x,rmulti *y,int product)
{
  uintmax_t a=libis_rget_significand_bits(x),b=libis_rget_significand_bits(y);
  uintmax_t bits=a+b;
  if(!product && a && b){
    mpfr_exp_t ex=mpfr_get_exp(x),ey=mpfr_get_exp(y);
    uintmax_t gap=ex>=ey ? (uintmax_t)ex-(uintmax_t)ey : (uintmax_t)ey-(uintmax_t)ex;
    if(gap>INT_MAX) LIBIS_FAIL();
    if(ex>=ey) b+=gap; else a+=gap;
    bits=MAX2(a,b)+1;
  }
  bits=(bits/GMP_NUMB_BITS+1)*GMP_NUMB_BITS;
  if(bits>INT_MAX || bits>MPFR_PREC_MAX) LIBIS_FAIL();
  return (int)bits;
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Precision is determined from the operands. Rounding: libis_get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = libis_radd_rr_exact(z, x, y);
 @endcode
 @see libis_rget_exp(), libis_rget_significand_bits(), libis_rround(), mpfr_add(), libis_get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 演算に必要な精度を入力から決める。 丸めは libis_get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_radd_rr_exact(z, x, y);
 @endcode
 @see libis_rget_exp(), libis_rget_significand_bits(), libis_rround(), mpfr_add(), libis_get_round_mode()
 @endif
 */
int libis_radd_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e;
  NULL_EXC3(z,x,y);
  libis_rround(z,exact_precision(x,y,0));
  if((e=abs(mpfr_add(z,x,y,libis_get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_rd(z, x, y);
 @endcode
 @see mpfr_add_d(), libis_get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_rd(z, x, y);
 @endcode
 @see mpfr_add_d(), libis_get_round_mode()
 @endif
 */
void libis_radd_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_add_d(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_dr(z, x, y);
 @endcode
 @see mpfr_add_d(), libis_get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_dr(z, x, y);
 @endcode
 @see mpfr_add_d(), libis_get_round_mode()
 @endif
 */
void libis_radd_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_add_d(z,y,x,libis_get_round_mode());
}

/**
 @if en
 @brief z = x - y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rsub_rr(z,x,y);
 @endcode
 @see mpfr_sub, libis_get_round_mode()
 @else
 @brief z = x - y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rsub_rr(z,x,y);
 @endcode
 @see mpfr_sub, libis_get_round_mode()
 @endif
 */
void libis_rsub_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_sub(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Precision is determined from the operands. Rounding: libis_get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = libis_rsub_rr_exact(z, x, y);
 @endcode
 @see libis_rget_exp(), libis_rget_significand_bits(), libis_rround(), mpfr_sub(), libis_get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 演算に必要な精度を入力から決める。 丸めは libis_get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_rsub_rr_exact(z, x, y);
 @endcode
 @see libis_rget_exp(), libis_rget_significand_bits(), libis_rround(), mpfr_sub(), libis_get_round_mode()
 @endif
 */
int libis_rsub_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e;
  NULL_EXC3(z,x,y);
  libis_rround(z,exact_precision(x,y,0));
  if((e=abs(mpfr_sub(z,x,y,libis_get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rsub_dr(z, x, y);
 @endcode
 @see mpfr_d_sub(), libis_get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rsub_dr(z, x, y);
 @endcode
 @see mpfr_d_sub(), libis_get_round_mode()
 @endif
 */
void libis_rsub_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_d_sub(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rsub_rd(z, x, y);
 @endcode
 @see mpfr_sub_d(), libis_get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rsub_rd(z, x, y);
 @endcode
 @see mpfr_sub_d(), libis_get_round_mode()
 @endif
 */
void libis_rsub_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_sub_d(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief z = x * y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rmul_rr(z,x,y);
 @endcode
 @see mpfr_mul, libis_get_round_mode()
 @else
 @brief z = x * y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rmul_rr(z,x,y);
 @endcode
 @see mpfr_mul, libis_get_round_mode()
 @endif
 */
void libis_rmul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_mul(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Precision is determined from the operands. Rounding: libis_get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = libis_rmul_rr_exact(z, x, y);
 @endcode
 @see libis_rget_significand_bits(), libis_rround(), mpfr_mul(), libis_get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 演算に必要な精度を入力から決める。 丸めは libis_get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_rmul_rr_exact(z, x, y);
 @endcode
 @see libis_rget_significand_bits(), libis_rround(), mpfr_mul(), libis_get_round_mode()
 @endif
 */
int libis_rmul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e;
  NULL_EXC3(z,x,y);
  libis_rround(z,exact_precision(x,y,1));
  if((e=abs(mpfr_mul(z,x,y,libis_get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rmul_rd(z, x, y);
 @endcode
 @see mpfr_mul_d(), libis_get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rmul_rd(z, x, y);
 @endcode
 @see mpfr_mul_d(), libis_get_round_mode()
 @endif
 */
void libis_rmul_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_mul_d(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rmul_dr(z, x, y);
 @endcode
 @see mpfr_mul_d(), libis_get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rmul_dr(z, x, y);
 @endcode
 @see mpfr_mul_d(), libis_get_round_mode()
 @endif
 */
void libis_rmul_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_mul_d(z,y,x,libis_get_round_mode());
}

/**
 @if en
 @brief z = x / y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rdiv_rr(z,x,y);
 @endcode
 @see mpfr_div, libis_get_round_mode()
 @else
 @brief z = x / y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rdiv_rr(z,x,y);
 @endcode
 @see mpfr_div, libis_get_round_mode()
 @endif
 */
void libis_rdiv_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_div(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Absolute value of the MPFR rounding indicator. Zero means the quotient is exact.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_rdiv_rr_rounding_check(z, x, y);
 @endcode
 @see mpfr_div(), libis_get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return MPFR の丸め判定値の絶対値。商が正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_rdiv_rr_rounding_check(z, x, y);
 @endcode
 @see mpfr_div(), libis_get_round_mode()
 @endif
 */
int libis_rdiv_rr_rounding_check(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  return abs(mpfr_div(z,x,y,libis_get_round_mode()));
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rdiv_rd(z, x, y);
 @endcode
 @see mpfr_div_d(), libis_get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rdiv_rd(z, x, y);
 @endcode
 @see mpfr_div_d(), libis_get_round_mode()
 @endif
 */
void libis_rdiv_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_div_d(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rdiv_dr(z, x, y);
 @endcode
 @see mpfr_d_div(), libis_get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rdiv_dr(z, x, y);
 @endcode
 @see mpfr_d_div(), libis_get_round_mode()
 @endif
 */
void libis_rdiv_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_d_div(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Sum of two absolute values `|x| + |y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_abs_abs_rr(z, x, y);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r(), libis_rset_r()
 @else
 @brief 絶対値二つの和 `|x| + |y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_abs_abs_rr(z, x, y);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r(), libis_rset_r()
 @endif
 */
void libis_radd_abs_abs_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  libis_rset_zero(a);
  libis_radd_abs_r(a,x);
  libis_radd_abs_r(a,y);
  libis_rset_r(z,a);
  RF(a);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rabs_sub_rr(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rabs_r()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rabs_sub_rr(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rabs_r()
 @endif
 */
void libis_rabs_sub_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  libis_rsub_rr(z,x,y);
  libis_rabs_r(z,z);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rabs_sub_rd(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rabs_r()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rabs_sub_rd(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rabs_r()
 @endif
 */
void libis_rabs_sub_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  libis_rsub_rd(z,x,y);
  libis_rabs_r(z,z);
}

/**
 @if en
 @brief z = x^y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rpow_rr(z,x,y);
 @endcode
 @see mpfr_pow, libis_get_round_mode()
 @else
 @brief z = x^y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rpow_rr(z,x,y);
 @endcode
 @see mpfr_pow, libis_get_round_mode()
 @endif
 */
void libis_rpow_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_pow(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. The double operand is converted exactly before evaluation. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rpow_rd(z, x, y);
 @endcode
 @see libis_rset_d(), libis_rpow_rr()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 倍精度の引数は演算前に正確に変換する。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rpow_rd(z, x, y);
 @endcode
 @see libis_rset_d(), libis_rpow_rr()
 @endif
 */
void libis_rpow_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  a=libis_rallocate_prec(DBL_MANT_DIG);
  libis_rset_d(a,y);
  libis_rpow_rr(z,x,a); // z=x^y
  RF(a);
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. The double operand is converted exactly before evaluation. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rpow_dr(z, x, y);
 @endcode
 @see libis_rset_d(), libis_rpow_rr()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 倍精度の引数は演算前に正確に変換する。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rpow_dr(z, x, y);
 @endcode
 @see libis_rset_d(), libis_rpow_rr()
 @endif
 */
void libis_rpow_dr(rmulti *z, double  x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,y);
  a=libis_rallocate_prec(DBL_MANT_DIG);
  libis_rset_d(a,x);
  libis_rpow_rr(z,a,y); // z=x^y
  RF(a);
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rpow_ri(z, x, y);
 @endcode
 @see mpfr_pow_si(), libis_get_round_mode()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rpow_ri(z, x, y);
 @endcode
 @see mpfr_pow_si(), libis_get_round_mode()
 @endif
 */
void libis_rpow_ri(rmulti *z, rmulti *x, int y)
{
  NULL_EXC2(z,x);
  mpfr_pow_si(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Product `x * 2^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rmul_2exp(y, x, n);
 @endcode
 @see mpfr_mul_2si(), libis_get_round_mode()
 @else
 @brief 積 `x * 2^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rmul_2exp(y, x, n);
 @endcode
 @see mpfr_mul_2si(), libis_get_round_mode()
 @endif
 */
void libis_rmul_2exp(rmulti *y, rmulti *x, int n)
{
  NULL_EXC2(x,y);
  mpfr_mul_2si(y,x,n,libis_get_round_mode());
}

/**
 @if en
 @brief Quotient `x / 2^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: libis_get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rdiv_2exp(y, x, n);
 @endcode
 @see mpfr_div_2si(), libis_get_round_mode()
 @else
 @brief 商 `x / 2^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは libis_get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rdiv_2exp(y, x, n);
 @endcode
 @see mpfr_div_2si(), libis_get_round_mode()
 @endif
 */
void libis_rdiv_2exp(rmulti *y, rmulti *x, int n)
{
  NULL_EXC2(x,y);
  mpfr_div_2si(y,x,n,libis_get_round_mode());
}

/**
 @if en
 @brief Store atan2(x,y) in radians. The first operand x is the vertical coordinate.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_ratan2_rr(z,x,y);
 @endcode
 @see mpfr_atan2, libis_get_round_mode()
 @else
 @brief atan2(x,y) をラジアンで格納する。第 1 被演算数 x が縦座標。
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_ratan2_rr(z,x,y);
 @endcode
 @see mpfr_atan2, libis_get_round_mode()
 @endif
 */
void libis_ratan2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_atan2(z,x,y,libis_get_round_mode());
}

/**
 @if en
 @brief Select the larger operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rmax2_rr(z, x, y);
 @endcode
 @see libis_ge_rr(), libis_rset_r()
 @else
 @brief 大きい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rmax2_rr(z, x, y);
 @endcode
 @see libis_ge_rr(), libis_rset_r()
 @endif
 */
void libis_rmax2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  if(libis_ge_rr(x,y)){ libis_rset_r(z,x); }
  else          { libis_rset_r(z,y); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rmin2_rr(z, x, y);
 @endcode
 @see libis_le_rr(), libis_rset_r()
 @else
 @brief 小さい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rmin2_rr(z, x, y);
 @endcode
 @see libis_le_rr(), libis_rset_r()
 @endif
 */
void libis_rmin2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  if(libis_le_rr(x,y)){ libis_rset_r(z,x); }
  else          { libis_rset_r(z,y); }
}

/**
 @if en
 @brief Store x if `x > y`, otherwise y, rounding upward.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 libis_rmax2_rr_up(z, x, y);
 @endcode
 @see libis_gt_rr(), mpfr_set()
 @else
 @brief `x > y` なら x、それ以外なら y を上向きに丸めて格納する。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 libis_rmax2_rr_up(z, x, y);
 @endcode
 @see libis_gt_rr(), mpfr_set()
 @endif
 */
void libis_rmax2_rr_up(rmulti *z, rmulti *x, rmulti *y)
{
  if(libis_gt_rr(x,y)){ mpfr_set(z,x,MPFR_RNDU); }
  else        { mpfr_set(z,y,MPFR_RNDU); }
}

/**
 @if en
 @brief Store x if `x < y`, otherwise y, rounding downward.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD.
 @code{.c}
 libis_rmin2_rr_down(z, x, y);
 @endcode
 @see libis_lt_rr(), mpfr_set()
 @else
 @brief `x < y` なら x、それ以外なら y を下向きに丸めて格納する。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD。
 @code{.c}
 libis_rmin2_rr_down(z, x, y);
 @endcode
 @see libis_lt_rr(), mpfr_set()
 @endif
 */
void libis_rmin2_rr_down(rmulti *z, rmulti *x, rmulti *y)
{
  if(libis_lt_rr(x,y)){ mpfr_set(z,x,MPFR_RNDD); }
  else        { mpfr_set(z,y,MPFR_RNDD); }
}

/**
 @if en
 @brief Truncate significant decimal digits toward zero.
 @param[out] y Initialized destination. May alias x.
 @param[in] x Initialized value. Signed zeros and nonfinite values pass through.
 @param[in] digits Significant digits. Nonpositive counts give signed zero for finite inputs.
 @details Round the decimal result using libis_get_round_mode(). Counts above both bit precisions copy x with that rounding. Caller retains both values. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rtrunc10_r(y, x, digits);
 @endcode
 @else
 @brief 十進の有効桁をゼロ方向に切り捨てる。
 @param[out] y 初期化済みの格納先。x への上書き可。
 @param[in] x 初期化済みの値。符号付きゼロと非有限値はそのまま転記する。
 @param[in] digits 有効桁数。0 以下なら有限値を同符号のゼロにする。
 @details 十進の結果を libis_get_round_mode() で丸める。桁数が入出力双方のビット精度を超える場合は同じ丸めで x を転記する。両変数は呼出側が所有する。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rtrunc10_r(y, x, digits);
 @endcode
 @endif
 */
void libis_rtrunc10_r(rmulti *y, rmulti *x, int digits)
{
  NULL_EXC2(y,x);
  if(!mpfr_number_p(x) || mpfr_zero_p(x)){ mpfr_set(y,x,MPFR_RNDN); return; }
  if(digits<=0){ mpfr_set_zero(y,mpfr_signbit(x) ? -1 : 1); return; }
  if(digits>mpfr_get_prec(x) && digits>mpfr_get_prec(y)){
    mpfr_set(y,x,libis_get_round_mode());
    return;
  }
  char *text=NULL;
  if(mpfr_asprintf(&text,"%.*RZe",digits-1,x)<0) LIBIS_FAIL();
  int status=mpfr_set_str(y,text,10,libis_get_round_mode());
  mpfr_free_str(text);
  if(status) LIBIS_FAIL();
}

/**
 @if en
 @brief Truncate significant binary digits toward zero.
 @param[out] y Initialized destination. May alias x.
 @param[in] x Initialized value. Signed zeros and nonfinite values pass through.
 @param[in] digits Significant digits. Nonpositive counts give signed zero for finite inputs.
 @details Truncate further if the destination has fewer bits. Caller retains both values. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 libis_rtrunc2_r(y, x, digits);
 @endcode
 @else
 @brief 二進の有効桁をゼロ方向に切り捨てる。
 @param[out] y 初期化済みの格納先。x への上書き可。
 @param[in] x 初期化済みの値。符号付きゼロと非有限値はそのまま転記する。
 @param[in] digits 有効桁数。0 以下なら有限値を同符号のゼロにする。
 @details 出力精度を超える分も切り捨てる。両変数は呼出側が所有する。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 libis_rtrunc2_r(y, x, digits);
 @endcode
 @endif
 */
void libis_rtrunc2_r(rmulti *y, rmulti *x, int digits)
{
  NULL_EXC2(y,x);
  if(!mpfr_number_p(x) || mpfr_zero_p(x)){ mpfr_set(y,x,MPFR_RNDN); return; }
  if(digits<=0){ mpfr_set_zero(y,mpfr_signbit(x) ? -1 : 1); return; }
  if(digits>=mpfr_get_prec(y) || digits>=mpfr_get_prec(x)){
    mpfr_set(y,x,MPFR_RNDZ);
    return;
  }
  mpfr_t a;
  mpfr_init2(a,digits);
  mpfr_set(a,x,MPFR_RNDZ);
  mpfr_set(y,a,MPFR_RNDZ);
  mpfr_clear(a);
}

/** @} */

//////////////////////////////////////////////////////////////////////

/** @name rmulti型の関数 z=z+f(x,y) */
/** @{ */

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_mul_rr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_mul_rr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_radd_rr()
 @endif
 */
void libis_radd_mul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  libis_rmul_rr(a,x,y); // a=x*y
  libis_radd_rr(z,z,a); // z=z+x*y
  RF(a);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = libis_radd_mul_rr_exact(z, x, y);
 @endcode
 @see libis_rmul_rr_exact(), libis_radd_rr_exact()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_radd_mul_rr_exact(z, x, y);
 @endcode
 @see libis_rmul_rr_exact(), libis_radd_rr_exact()
 @endif
 */
int libis_radd_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e=0;
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  e+=libis_rmul_rr_exact(a,x,y); // a=x*y
  e+=libis_radd_rr_exact(z,z,a); // z=z+x*y
  RF(a);
  return e;
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_radd_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_radd_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_radd_rr()
 @endif
 */
void libis_radd_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws)
{
  NULL_EXC3(z,x,y);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in libis_radd_mul_rr_ws().\n",n_rws); }
  libis_rmul_rr(rws[0],x,y); // rws[0]=x*y
  libis_radd_rr(z,z,rws[0]); // z=z+x*y
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_mul_rd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_mul_rd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_radd_rr()
 @endif
 */
void libis_radd_mul_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  RAp(a,z);
  libis_rmul_rd(a,x,y); // a=x*y
  libis_radd_rr(z,z,a);   // z=z+x*y
  RF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rsub_mul_rr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rsub_mul_rr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr()
 @endif
 */
void libis_rsub_mul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  libis_rmul_rr(a,x,y); // a=x*y
  libis_rsub_rr(z,z,a); // z=z-x*y
  RF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = libis_rsub_mul_rr_exact(z, x, y);
 @endcode
 @see libis_rmul_rr_exact(), libis_rsub_rr_exact()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_rsub_mul_rr_exact(z, x, y);
 @endcode
 @see libis_rmul_rr_exact(), libis_rsub_rr_exact()
 @endif
 */
int libis_rsub_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e=0;
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  e+=libis_rmul_rr_exact(a,x,y); // a=x*y
  e+=libis_rsub_rr_exact(z,z,a); // z=z-x*y
  RF(a);
  return e;
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rsub_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rsub_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr()
 @endif
 */
void libis_rsub_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws)
{
  NULL_EXC3(z,x,y);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in libis_rsub_mul_rr_ws().\n",n_rws); }
  libis_rmul_rr(rws[0],x,y); // a=x*y
  libis_rsub_rr(z,z,rws[0]); // z=z-x*y
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_rsub_mul_rd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rsub_mul_rd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_rsub_rr()
 @endif
 */
void libis_rsub_mul_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  RAp(a,z);
  libis_rmul_rd(a,x,y); // a=x*y
  libis_rsub_rr(z,z,a);   // z=z-x*y
  RF(a);
}


/** @} */

/////////////////////////////////////////////////////////////////

/** @name rmulti型の２入力の数学演算子 */
/** @{ */

/**
 @if en
 @brief Sum of three absolute values `|x0| + |x1| + |x2|`.
 @param[out] z Result storage.
 @param[in] x0 Input value.
 @param[in] x1 Input value.
 @param[in] x2 Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_radd_abs_abs_abs_rrr(z, x0, x1, x2);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r(), libis_rset_r()
 @else
 @brief 絶対値三つの和 `|x0| + |x1| + |x2|`。
 @param[out] z 結果の格納先。
 @param[in] x0 入力値。
 @param[in] x1 入力値。
 @param[in] x2 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_radd_abs_abs_abs_rrr(z, x0, x1, x2);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r(), libis_rset_r()
 @endif
 */
void libis_radd_abs_abs_abs_rrr(rmulti *z, rmulti *x0, rmulti *x1, rmulti *x2)
{
  rmulti *a=NULL;
  NULL_EXC4(z,x0,x1,x2);
  RAp(a,z);
  libis_rset_zero(a);
  libis_radd_abs_r(a,x0);
  libis_radd_abs_r(a,x1);
  libis_radd_abs_r(a,x2);
  libis_rset_r(z,a);
  RF(a);
}

/** @} */

//////////////////////////////////////////////////////////////////////

/** @name rmulti型の値の比較に関する関数 */
/** @{ */

/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_rr(x, y);
 @endcode
 @see mpfr_cmp()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_rr(x, y);
 @endcode
 @see mpfr_cmp()
 @endif
 */
int libis_cmp_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return (+mpfr_cmp  (x,y));}
/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_dr(x, y);
 @endcode
 @see mpfr_cmp_d()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_dr(x, y);
 @endcode
 @see mpfr_cmp_d()
 @endif
 */
int libis_cmp_dr(double  x, rmulti *y) { NULL_EXC1(y);   return (-mpfr_cmp_d(y,x));}
/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_rd(x, y);
 @endcode
 @see mpfr_cmp_d()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_rd(x, y);
 @endcode
 @see mpfr_cmp_d()
 @endif
 */
int libis_cmp_rd(rmulti *x, double  y) { NULL_EXC1(x);   return (+mpfr_cmp_d(x,y));}
/**
 @if en
 @brief Test `x == y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_eq_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_eq_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_eq_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)==0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_ne_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_ne_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_ne_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)!=0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_gt_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_gt_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_gt_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)>0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_ge_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_ge_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_ge_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)>=0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_lt_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_lt_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_lt_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)<0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_rr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief libis_cmp_rr() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_rr(x, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_le_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!libis_ris_nan(x) && !libis_ris_nan(y) && libis_cmp_rr(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_dr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @else
 @brief libis_cmp_dr() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_dr(x, y);
 @endcode
 @see libis_cmp_dr()
 @endif
 */
int libis_le_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!libis_dis_nan(x) && !libis_ris_nan(y) && libis_cmp_dr(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_rd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @else
 @brief libis_cmp_rd() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_rd(x, y);
 @endcode
 @see libis_cmp_rd()
 @endif
 */
int libis_le_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!libis_ris_nan(x) && !libis_dis_nan(y) && libis_cmp_rd(x,y)<=0); }

/**
 @if en
 @brief Three-way comparison `|x| vs |y|`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_abs_rr(x, y);
 @endcode
 @see libis_rabs_r(), libis_cmp_rr()
 @else
 @brief 三方向比較 `|x| vs |y|`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_abs_rr(x, y);
 @endcode
 @see libis_rabs_r(), libis_cmp_rr()
 @endif
 */
int libis_cmp_abs_rr(rmulti *x, rmulti *y)
{
  int value;  
  rmulti *ax=NULL,*ay=NULL;
  NULL_EXC2(x,y);
  RAp(ax,x); RAp(ay,y);
  libis_rabs_r(ax,x); libis_rabs_r(ay,y);
  value=libis_cmp_rr(ax,ay);
  RF(ax); RF(ay);
  return value;
}

/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @endif
 */
int libis_eq_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return libis_ris_number(x) && libis_ris_number(y) && libis_cmp_abs_rr(x,y)==0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @endif
 */
int libis_gt_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return libis_ris_number(x) && libis_ris_number(y) && libis_cmp_abs_rr(x,y)>0;  }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @endif
 */
int libis_ge_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return libis_ris_number(x) && libis_ris_number(y) && libis_cmp_abs_rr(x,y)>=0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @endif
 */
int libis_lt_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return libis_ris_number(x) && libis_ris_number(y) && libis_cmp_abs_rr(x,y)<0;  }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_cmp_abs_rr(x,y)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_abs_rr(x, y);
 @endcode
 @see libis_cmp_abs_rr()
 @endif
 */
int libis_le_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return libis_ris_number(x) && libis_ris_number(y) && libis_cmp_abs_rr(x,y)<=0; }

/**
 @if en
 @brief Three-way comparison `|x-y| vs z`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] z Operand z.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_dist_rrr(x, y, z);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_sub_rr(), libis_cmp_rr()
 @else
 @brief 三方向比較 `|x-y| vs z`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] z 被演算数 z。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_dist_rrr(x, y, z);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_sub_rr(), libis_cmp_rr()
 @endif
 */
int libis_cmp_dist_rrr(rmulti *x, rmulti *y, rmulti *z)
{
  rmulti *a=NULL;
  int value;
  NULL_EXC3(x,y,z);
  a=libis_rallocate_prec(MAX2(libis_rget_prec(x),libis_rget_prec(y)));
  libis_rabs_sub_rr(a,x,y);
  value=libis_cmp_rr(a,z);
  RF(a);
  return value;
}

/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @endif
 */
int libis_eq_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return libis_ris_number(x) && libis_ris_number(y) && libis_ris_number(z) && libis_cmp_dist_rrr(x,y,z)==0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @endif
 */
int libis_ge_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return libis_ris_number(x) && libis_ris_number(y) && libis_ris_number(z) && libis_cmp_dist_rrr(x,y,z)>=0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @endif
 */
int libis_gt_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return libis_ris_number(x) && libis_ris_number(y) && libis_ris_number(z) && libis_cmp_dist_rrr(x,y,z)> 0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @endif
 */
int libis_le_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return libis_ris_number(x) && libis_ris_number(y) && libis_ris_number(z) && libis_cmp_dist_rrr(x,y,z)<=0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @else
 @brief 判定式は `libis_ris_number(x)&&libis_ris_number(y)&&libis_ris_number(z)&&libis_cmp_dist_rrr(x,y,z)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_dist_rrr(x, y, z);
 @endcode
 @see libis_cmp_dist_rrr()
 @endif
 */
int libis_lt_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return libis_ris_number(x) && libis_ris_number(y) && libis_ris_number(z) && libis_cmp_dist_rrr(x,y,z)< 0; }

/**
 @if en
 @brief Three-way comparison `|x-y| vs z`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] z Operand z.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = libis_cmp_dist_rdd(x, y, z);
 @endcode
 @see libis_rabs_sub_rd(), libis_cmp_rd()
 @else
 @brief 三方向比較 `|x-y| vs z`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] z 被演算数 z。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = libis_cmp_dist_rdd(x, y, z);
 @endcode
 @see libis_rabs_sub_rd(), libis_cmp_rd()
 @endif
 */
int libis_cmp_dist_rdd(rmulti *x, double y, double z)
{
  rmulti *a=NULL;
  int value;
  NULL_EXC1(x);
  RAp(a,x);
  libis_rabs_sub_rd(a,x,y);
  value=libis_cmp_rd(a,z);
  RF(a);
  return value;
}

/**
 @if en
 @brief Test `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @else
 @brief 判定式は `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @endif
 */
int libis_eq_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return libis_ris_number(x) && isfinite(y) && isfinite(z) && libis_cmp_dist_rdd(x,y,z)==0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @else
 @brief 判定式は `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @endif
 */
int libis_ge_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return libis_ris_number(x) && isfinite(y) && isfinite(z) && libis_cmp_dist_rdd(x,y,z)>=0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @else
 @brief 判定式は `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @endif
 */
int libis_gt_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return libis_ris_number(x) && isfinite(y) && isfinite(z) && libis_cmp_dist_rdd(x,y,z)> 0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @else
 @brief 判定式は `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @endif
 */
int libis_le_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return libis_ris_number(x) && isfinite(y) && isfinite(z) && libis_cmp_dist_rdd(x,y,z)<=0; }
/**
 @if en
 @brief Test `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @else
 @brief 判定式は `libis_ris_number(x)&&isfinite(y)&&isfinite(z)&&libis_cmp_dist_rdd(x,y,z)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差を x の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_dist_rdd(x, y, z);
 @endcode
 @see libis_cmp_dist_rdd()
 @endif
 */
int libis_lt_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return libis_ris_number(x) && isfinite(y) && isfinite(z) && libis_cmp_dist_rdd(x,y,z)< 0; }

/** @} */

//////////////////////////////////////////////////////////////////

//EOF
