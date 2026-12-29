/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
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

#define RAp(X,Y) ((X)=rallocate_prec(rget_prec(Y)))
#define RF(X) ((X)=rmfree(X))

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
 @else
 @brief rmulti型のメモリ割り当ての際に使用される精度のデフォルト値の設定.
 @details 設定された浮動小数点数の仮数の桁数(ビット数)のデフォルト値は @ref rallocate でrmulti型を初期化する際に使用される.
 @param[in] prec 浮動小数点数の仮数の桁数(ビット数).
 既存の値を変更しない。戻り値・丸めなし。MPFR の mpfr_set_default_prec と samples/c/solve.c 参照。
 @endif
 */
void set_default_prec(int prec)
{
  mpfr_set_default_prec(prec);
}

/**
 @if en
 @brief Read the MPFR precision used by future default allocations.
 @return Significand length in bits, converted to int. No rounding or allocation.
 @see mpfr_get_default_prec and test/numerical/manual.c.
 @else
 @brief rmulti型のメモリ割り当ての際に使用される精度のデフォルト値の取得.
 @return prec 浮動小数点数の仮数の桁数(ビット数).
 int で表せる精度を使う。丸め・確保なし。mpfr_get_default_prec と test/numerical/manual.c 参照。
 @endif
 */
int get_default_prec()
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
 @else
 @brief     rmulti型の丸めモードの状態の設定.
 @details   丸めモードの状態 mode を整数の定数で設定する.
            近接値への丸めはMPFR_RNDN,
            上への丸めはMPFR_RNDU,
            下への丸めはMPFR_RNDD,
            零への丸めはMPFR_RNDZを指定する.
            これらの定数はMPFR(http://www.mpfr.org/)で定義されたマクロである.
 @param[in] mode rmulti型の丸めモードの状態を指定する.
 検査・戻り値なし。共有状態なので変更前の値を保存し計算後に戻す。test/numerical/manual.c 参照。
 @endif
 */
void set_round_mode(mpfr_rnd_t mode)
{
  __default_round_mode=mode;
}

/**
 @if en
 @brief Read the shared scalar rounding mode.
 @return Current MPFR mode, initially MPFR_RNDN. No rounding or allocation.
 @see set_round_mode(), MPFR rounding modes and test/numerical/manual.c.
 @else
 @brief   rmulti型の丸めモードの状態の取得.
 @details 丸めモードの状態を表す整数の定数が返される.
          近接値への丸めはMPFR_RNDN,
          上への丸めはMPFR_RNDU,
          下への丸めはMPFR_RNDD,
          零への丸めはMPFR_RNDZが返される.
          これらの定数はMPFR(http://www.mpfr.org/)で定義されたマクロである.
 @return  rmulti型の丸めモードの状態を返す.
 初期値は MPFR_RNDN。丸め・確保なし。test/numerical/manual.c 参照。
 @endif
 */
mpfr_rnd_t get_round_mode()
{
  return __default_round_mode;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name rmulti型の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate a scalar.
 @return Owned value. Release once with rmfree().
 @details No arguments. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = rallocate();
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief スカラーの確保。
 @return 呼出側所有。rmfree() で一度だけ解放する。
 @details 引数なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = rallocate();
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti *rallocate(void)
{
  rmulti *x=libis_try_real(mpfr_get_default_prec(),NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a real initialized to NaN.
 @param[in] prec Valid MPFR significand length in bits.
 @return A fresh owned scalar. Release once with rmfree().
 No rounding occurs. A failed library allocation invokes LIBIS_FAIL.
 @see MPFR manual, Initialization Functions. Example in samples/c/precision.c.
 @else
 @brief  rmulti型の精度を指定しての新規生成.
 @details 
   rmulti型の構造体のメモリを割り当てとそのメンバのメモリ割当などの初期化作業が行われる.
   初期化後にはrmulti型へのポインタが返される.
   浮動小数点数の値はNaNに設定される.
   浮動小数点数の仮数の精度(ビット数)は指定した prec の値が使用される.
   初期化後の仮数の精度(ビット数)の再初期化は関数@ref rround により行う.
   初期化されたrmulti型の終了処理は関数@ref rmfree により行う.
 @param[in]  prec 浮動小数点数の仮数の桁数(ビット数)を指定する.
 @return 初期化されたrmulti型へのポインタを返す．
 確保失敗時は LIBIS_FAIL を呼ぶ。丸めなし。例は samples/c/precision.c、仕様は MPFR Manual の Initialization Functions 参照。
 @endif
 */
rmulti *rallocate_prec(int prec)
{
  rmulti *x=libis_try_real(prec,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a copy of y.
 @param[in] y Operand y.
 @return Owned value. Release once with rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = rallocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief y の複製を確保。
 @param[in] y 被演算数 y。
 @return 呼出側所有。rmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = rallocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti *rallocate_clone(rmulti *y)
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
 @see rallocate_prec(), samples/c/precision.c and MPFR mpfr_clear.
 @else
 @brief   rmulti型の終了処理.
 @details 初期化されたrmulti型の構造体およびそのメンバなどのメモリの開放を行う.
          rmulti型の構造体のメモリ割り当ておよび初期化は関数@ref rallocate , @ref rallocate_prec , @ref rallocate_clone , @ref rbin_load により行われる.
 @param[in]  x 初期化されたrmulti型ポインタ.
 @details メモリが開放される。これ以降はアクセス不可.
 @return       NULLポインタを常に返す.
 NULL も受け付ける。別名のポインタも無効になる。丸めなし。例は samples/c/precision.c、MPFR の mpfr_clear 参照。
 @endif
 */
rmulti *rmfree(rmulti *x)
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
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Rounding: get_round_mode().
 @code{.c}
 rround(x, prec);
 @endcode
 @see mpfr_prec_round(), get_round_mode()
 @else
 @brief 丸めを伴う精度変更。
 @param[in,out] x 更新対象。
 @param[in] prec 有効な仮数精度（ビット）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 丸めは get_round_mode()。
 @code{.c}
 rround(x, prec);
 @endcode
 @see mpfr_prec_round(), get_round_mode()
 @endif
 */
void rround(rmulti *x, int prec)
{
  mpfr_prec_round(x,prec,get_round_mode());
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rclone_r(y, x);
 @endcode
 @see rround(), rget_prec(), mpfr_set(), get_round_mode()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rclone_r(y, x);
 @endcode
 @see rround(), rget_prec(), mpfr_set(), get_round_mode()
 @endif
 */
void rclone_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  if(y==x){ return; }
  rround(y,rget_prec(x));
  mpfr_set(y,x,get_round_mode());
}

/**
 @if en
 @brief Exchange operands.
 @param[in,out] x Value to update.
 @param[in,out] y Value to update.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rswap(x, y);
 @endcode
 @see mpfr_swap()
 @else
 @brief 値の交換。
 @param[in,out] x 更新対象。
 @param[in,out] y 更新対象。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rswap(x, y);
 @endcode
 @see mpfr_swap()
 @endif
 */
void rswap(rmulti *x, rmulti *y)
{
  NULL_EXC2(x,y);
  mpfr_swap(x,y);
}

/**
 @if en
 @brief Allocate a scalar `2^(-prec)`.
 @param[in] prec Valid significand precision in bits.
 @return Owned value. Release once with rmfree().
 @details Arguments are passed by value.
 @code{.c}
 rmulti * result = rmepsilon(prec);
 @endcode
 @see rallocate_prec(), rset_one(), rdiv_2exp()
 @else
 @brief スカラーの確保 `2^(-prec)`。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。rmfree() で一度だけ解放する。
 @details 引数は値渡し。
 @code{.c}
 rmulti * result = rmepsilon(prec);
 @endcode
 @see rallocate_prec(), rset_one(), rdiv_2exp()
 @endif
 */
rmulti *rmepsilon(int prec)
{
  rmulti *eps=NULL;
  eps=rallocate_prec(prec);  // allocate
  rset_one(eps);             // eps=1
  rdiv_2exp(eps,eps,prec);   // eps=1/2^n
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
 @else
 @brief       rmulti型の浮動小数点数の精度(ビット数)を取得.
 @param[in] x 初期化済みのrmulti型.
 @return      取得されたビット数の値.
 x の所有権は変わらない。NULL はエラー。丸めなし。mpfr_get_prec と test/numerical/manual.c 参照。
 @endif
 */
int rget_prec(rmulti *x)
{
  NULL_EXC1(x);
  return (int)mpfr_get_prec(x);
}

/**
 @if en
 @brief Binary exponent.
 @param[in] x Input value.
 @return Binary exponent (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = rget_exp(x);
 @endcode
 @see mpfr_get_exp()
 @else
 @brief 二進指数。
 @param[in] x 入力値。
 @return 二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rget_exp(x);
 @endcode
 @see mpfr_get_exp()
 @endif
 */
int rget_exp(rmulti *x)
{
  NULL_EXC1(x);
  return (int)mpfr_get_exp(x);
}

/**
 @if en
 @brief Sign.
 @param[in] x Input value.
 @return Sign (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = rget_sgn(x);
 @endcode
 @see rmulti.c
 @else
 @brief 符号。
 @param[in] x 入力値。
 @return 符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rget_sgn(x);
 @endcode
 @see rmulti.c
 @endif
 */
int rget_sgn(rmulti *x)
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
 int result = rget_sgn_not0(x);
 @endcode
 @see rget_sgn()
 @else
 @brief ゼロを +1 とする符号。
 @param[in] x 入力値。
 @return ゼロを +1 とする符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rget_sgn_not0(x);
 @endcode
 @see rget_sgn()
 @endif
 */
int rget_sgn_not0(rmulti *x)
{
  NULL_EXC1(x);
  return (rget_sgn(x)>=0)?1:-1;
}

/**
 @if en
 @brief Limb count for the significand.
 @param[in] x Input value.
 @return Limb count for the significand (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = rget_size(x);
 @endcode
 @see rmulti.c
 @else
 @brief 仮数の格納に必要なリム数。
 @param[in] x 入力値。
 @return 仮数の格納に必要なリム数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rget_size(x);
 @endcode
 @see rmulti.c
 @endif
 */
int rget_size(rmulti *x)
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
 @return Significant bit length excluding trailing zeros (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = rget_length(x);
 @endcode
 @see ris_number(), ris_zero(), rget_size()
 @else
 @brief 末尾のゼロを除く仮数ビット長。
 @param[in] x 入力値。
 @return 末尾のゼロを除く仮数ビット長（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = rget_length(x);
 @endcode
 @see ris_number(), ris_zero(), rget_size()
 @endif
 */
int rget_length(rmulti *x)
{
  mp_limb_t mask;
  int i,j,n,done,bits;
  if(!ris_number(x) || ris_zero(x)){ return 0; }
  n=rget_size(x);
  bits=n*GMP_NUMB_BITS;
  done=0;
  for(i=0; done==0 && i<n; i++){
    mask=1;
    for(j=0; done==0 && j<GMP_NUMB_BITS; j++){
      if((x->_mpfr_d[i]) & mask){ done=1; }
      else                      { bits--; }
      mask=mask<<1;
    }
  }
  return bits;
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
 int result = ris_nan(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_nan_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_nan(x);
 @endcode
 @see rmulti.c
 @endif
 */
int ris_nan(rmulti *x)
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
 int result = ris_inf(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_inf_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_inf(x);
 @endcode
 @see rmulti.c
 @endif
 */
int ris_inf(rmulti *x)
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
 int result = ris_finite(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_number_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_finite(x);
 @endcode
 @see rmulti.c
 @endif
 */
int ris_finite(rmulti *x)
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
 int result = ris_number(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_number_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_number(x);
 @endcode
 @see rmulti.c
 @endif
 */
int ris_number(rmulti *x)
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
 int result = ris_zero(x);
 @endcode
 @see rmulti.c
 @else
 @brief 条件判定 `mpfr_zero_p(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = ris_zero(x);
 @endcode
 @see rmulti.c
 @endif
 */
int ris_zero(rmulti *x)
{
  return mpfr_zero_p(x);
}

/**
 @if en
 @brief Evaluate the predicate `(!ris_nan(x)&&rget_sgn(x)>0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = ris_positive(x);
 @endcode
 @see ris_nan(), rget_sgn()
 @else
 @brief 条件判定 `(!ris_nan(x)&&rget_sgn(x)>0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_positive(x);
 @endcode
 @see ris_nan(), rget_sgn()
 @endif
 */
int ris_positive(rmulti *x)
{
  NULL_EXC1(x);
  return (!ris_nan(x) && rget_sgn(x)>0);
}

/**
 @if en
 @brief Evaluate the predicate `(!ris_nan(x)&&rget_sgn(x)<0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = ris_negative(x);
 @endcode
 @see ris_nan(), rget_sgn()
 @else
 @brief 条件判定 `(!ris_nan(x)&&rget_sgn(x)<0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_negative(x);
 @endcode
 @see ris_nan(), rget_sgn()
 @endif
 */
int ris_negative(rmulti *x)
{
  NULL_EXC1(x);
  return (!ris_nan(x) && rget_sgn(x)<0);
}

/**
 @if en
 @brief Evaluate the predicate `integer(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = ris_integer(x);
 @endcode
 @see rfloor_r(), eq_rr()
 @else
 @brief 条件判定 `integer(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = ris_integer(x);
 @endcode
 @see rfloor_r(), eq_rr()
 @endif
 */
int ris_integer(rmulti *x)
{
  int value;
  rmulti *y=NULL;
  NULL_EXC1(x);
  RAp(y,x);
  rfloor_r(y,x);
  value=eq_rr(y,x);
  RF(y);
  return value;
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
 @param[in] f MPFR format suffix.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 rprint(x, name, f, digits);
 @endcode
 @see mpfr_printf()
 @else
 @brief 書式を指定した実数の表示。
 @param[in] x 入力値。
 @param[in] name 表示名。
 @param[in] f MPFR の書式接尾辞。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rprint(x, name, f, digits);
 @endcode
 @see mpfr_printf()
 @endif
 */
void rprint(rmulti *x, const char *name, const char *f, int digits)
{
  char format[128];
  NULL_EXC2(x,f);
  LIBIS_FORMAT(format,"%%.%dR%s\n",digits,f);
  if(name!=NULL){ printf("%s",name); }
  if(x==NULL){ printf("NULL\n"); return; }
  mpfr_printf(format,x);
}

/**
 @if en
 @brief Print the internal representation.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. NULL_EXC checks the designated pointers.
 @code{.c}
 rput(x);
 @endcode
 @see mpfr_regular_p(), rget_prec(), rget_sgn(), mpfr_custom_get_size(), rget_exp()
 @else
 @brief 内部表現の表示。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rput(x);
 @endcode
 @see mpfr_regular_p(), rget_prec(), rget_sgn(), mpfr_custom_get_size(), rget_exp()
 @endif
 */
void rput(rmulti *x)
{
  int i,k;
  NULL_EXC1(x);
  if(!mpfr_regular_p(x)){
    printf("prec=%4d, sgn=%+d, exp=n/a, digits=n/a\n",rget_prec(x),rget_sgn(x));
    return;
  }
  k=(int)(mpfr_custom_get_size(rget_prec(x))*8/GMP_LIMB_BITS);
  printf("prec=%4d, sgn=%+d, exp=%4d, digits=",rget_prec(x),rget_sgn(x),rget_exp(x));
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
 rput_info(x, name);
 @endcode
 @see mpfr_printf(), mpfr_regular_p(), rget_size()
 @else
 @brief 値と格納形式の表示。
 @param[in] x 入力値。
 @param[in] name 表示名。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rput_info(x, name);
 @endcode
 @see mpfr_printf(), mpfr_regular_p(), rget_size()
 @endif
 */
void rput_info(rmulti *x, char *name)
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
  printf("%s->size=%d\n",name,(k=rget_size(x)));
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
 rbin_save(x, fid);
 @endcode
 @see libis_real_write()
 @else
 @brief スカラーのバイナリ保存。
 @param[in] x 入力値。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rbin_save(x, fid);
 @endcode
 @see libis_real_write()
 @endif
 */
void rbin_save(rmulti *x, FILE *fid)
{
  if(libis_real_write(fid,x)) LIBIS_FAIL();
}

/**
 @if en
 @brief Read a binary scalar record.
 @param[in] fid Open binary stream retained by caller.
 @return Owned value. Release once with rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 rmulti * result = rbin_load(fid);
 @endcode
 @see libis_real_read()
 @else
 @brief スカラーのバイナリ読込。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @return 呼出側所有。rmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti * result = rbin_load(fid);
 @endcode
 @see libis_real_read()
 @endif
 */
rmulti *rbin_load(FILE *fid)
{
  rmulti *x;
  if(libis_real_read(fid,&x)) LIBIS_FAIL();
  return x;
}

/* Consume complete blocks before growing storage. A header alone must not
 * cause a large allocation. This also works on pipes and concatenated records.
 * Legacy special values have unused limbs, but all must still be present. */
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
 @return 0 on success, 1 on failure. Release a successful result with rmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_real_read(stream, out);
 @endcode
 @see mpfr_get_emin_min(), mpfr_get_emax_max(), mpfr_init2()
 @else
 @brief 実数レコードの読込と検査。
 @param[in] stream バイナリ入力ストリーム。
 @param[out] out 結果の格納先。
 @return 成功時 0、失敗時 1。成功時の出力は rmfree() で解放する。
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
 @brief Parse numeric text.
 @param[out] x Result storage.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rset_s(x, s);
 @endcode
 @see rget_prec(), callocate_prec(), icset_s(), irmid_r()
 @else
 @brief 数値文字列の変換。
 @param[out] x 結果の格納先。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rset_s(x, s);
 @endcode
 @see rget_prec(), callocate_prec(), icset_s(), irmid_r()
 @endif
 */
void rset_s(rmulti *x, char *s)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=rget_prec(x);
  a0=callocate_prec(prec);
  a1=callocate_prec(prec);  
  icset_s(a0,a1,s);  
  irmid_r(x,C_R(a0),C_R(a1));
}

// y=x
/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rset_r(y, x);
 @endcode
 @see mpfr_set(), get_round_mode()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_r(y, x);
 @endcode
 @see mpfr_set(), get_round_mode()
 @endif
 */
void rset_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  if(y==x){ return; }
  mpfr_set(y,x,get_round_mode());
}

/**
 @if en
 @brief Store a double at the destination precision using get_round_mode().
 @param[out] x Initialized caller-owned scalar. NULL triggers the error handler.
 @param[in] value Double passed by value. No return status.
 @see MPFR mpfr_set_d and samples/c/solve.c.
 @else
 @brief rmulti型の浮動小数点数を倍精度浮動小数点数から設定.
 @param[in,out]  x     [in]初期化済みのrmulti型.[out]値が設定されたrmulti型.
 @param[in]      value 浮動小数点数に変換される値.
 呼出側所有の x の精度に get_round_mode() で丸める。NULL はエラー。戻り値なし。MPFR の mpfr_set_d と samples/c/solve.c 参照。
 @endif
 */
void rset_d(rmulti *x, double value)
{
  NULL_EXC1(x);
  mpfr_set_d(x,value,get_round_mode());
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] value Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rset_i(x, value);
 @endcode
 @see mpfr_set_si(), get_round_mode()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] value 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_i(x, value);
 @endcode
 @see mpfr_set_si(), get_round_mode()
 @endif
 */
void rset_i(rmulti *x, int value)
{
  NULL_EXC1(x);
  mpfr_set_si(x,value,get_round_mode());
}

/**
 @if en
 @brief Assign signed infinity.
 @param[out] x Result storage.
 @param[in] sgn Sign of infinity.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rset_inf(x, sgn);
 @endcode
 @see mpfr_set_inf()
 @else
 @brief 符号付き無限大の設定。
 @param[out] x 結果の格納先。
 @param[in] sgn 無限大の符号。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_inf(x, sgn);
 @endcode
 @see mpfr_set_inf()
 @endif
 */
void rset_inf(rmulti *x, int sgn)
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
 rset_nan(x);
 @endcode
 @see mpfr_set_nan()
 @else
 @brief NaN の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_nan(x);
 @endcode
 @see mpfr_set_nan()
 @endif
 */
void rset_nan(rmulti *x)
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
 rset_zero(x);
 @endcode
 @see rset_i()
 @else
 @brief ゼロの設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_zero(x);
 @endcode
 @see rset_i()
 @endif
 */
void rset_zero(rmulti *x)
{
  NULL_EXC1(x);
  rset_i(x,0);
}

/**
 @if en
 @brief Assign one.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rset_one(x);
 @endcode
 @see rset_i()
 @else
 @brief 1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_one(x);
 @endcode
 @see rset_i()
 @endif
 */
void rset_one(rmulti *x)
{
  NULL_EXC1(x);
  rset_i(x,1);
}

/**
 @if en
 @brief Assign −1.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rset_one_neg(x);
 @endcode
 @see rset_i()
 @else
 @brief −1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_one_neg(x);
 @endcode
 @see rset_i()
 @endif
 */
void rset_one_neg(rmulti *x)
{
  NULL_EXC1(x);
  rset_i(x,-1);
}

/**
 @if en
 @brief Generate a pseudorandom value.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rset_rand(x);
 @endcode
 @see rset_d(), genrand_int32()
 @else
 @brief 疑似乱数の生成。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rset_rand(x);
 @endcode
 @see rset_d(), genrand_int32()
 @endif
 */
void rset_rand(rmulti *x)
{
  NULL_EXC1(x);
  /* generates a random number on [0,0xffffffff]-interval */
  rset_d(x,((double)genrand_int32())/0xffffffff);
}

/** @} */

///////////////////////////////////////////////////////////

/** @name rmulti型の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Convert to double using get_round_mode().
 @param[in] x Initialized borrowed real. NULL triggers the error handler.
 @return Rounded double. Check range and special values before use.
 @see MPFR mpfr_get_d and samples/c/solve.c.
 @else
 @brief rmulti型を倍精度型に変換.
 @param[in] x 呼出側所有の実数。NULL はエラー。
 @return get_round_mode() に従い丸めた double。範囲と特殊値に注意。MPFR の mpfr_get_d と samples/c/solve.c 参照。
 @endif
 */
double rget_d(rmulti *x)
{
  NULL_EXC1(x);
  return mpfr_get_d(x,get_round_mode());
}

/**
 @if en
 @brief Integer conversion.
 @param[in] x Input value.
 @return Integer conversion (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 int result = rget_i(x);
 @endcode
 @see mpfr_get_si(), get_round_mode()
 @else
 @brief 整数への変換。
 @param[in] x 入力値。
 @return 整数への変換（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rget_i(x);
 @endcode
 @see mpfr_get_si(), get_round_mode()
 @endif
 */
int rget_i(rmulti *x)
{
  NULL_EXC1(x);
  return (int)mpfr_get_si(x,get_round_mode());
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
 rneg_r(y,x);
 @endcode
 @see mpfr_neg, get_round_mode()
 @else
 @brief y = -x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rneg_r(y,x);
 @endcode
 @see mpfr_neg, get_round_mode()
 @endif
 */
void rneg_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  mpfr_neg(y,x,get_round_mode());
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rneg_d(y, x);
 @endcode
 @see mpfr_set_d(), get_round_mode()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rneg_d(y, x);
 @endcode
 @see mpfr_set_d(), get_round_mode()
 @endif
 */
void rneg_d(rmulti *y, double x)
{
  NULL_EXC1(y);
  mpfr_set_d(y,-x,get_round_mode());
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rinv_r(y, x);
 @endcode
 @see rdiv_dr()
 @else
 @brief 逆数 `1/x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rinv_r(y, x);
 @endcode
 @see rdiv_dr()
 @endif
 */
void rinv_r(rmulti *y, rmulti *x){
  NULL_EXC2(y,x);
  rdiv_dr(y,1,x);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 rinv_d(y, x);
 @endcode
 @see rset_one(), rdiv_rd()
 @else
 @brief 逆数 `1/x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rinv_d(y, x);
 @endcode
 @see rset_one(), rdiv_rd()
 @endif
 */
void rinv_d(rmulti *y, double x)
{
  NULL_EXC1(y);
  rset_one(y);
  rdiv_rd(y,y,x);
}

/**
 @if en
 @brief Evaluate the scalar function `floor(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rfloor_r(y, x);
 @endcode
 @see mpfr_floor()
 @else
 @brief スカラー関数の計算 `floor(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rfloor_r(y, x);
 @endcode
 @see mpfr_floor()
 @endif
 */
void rfloor_r(rmulti *y, rmulti *x)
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
 rceil_r(y, x);
 @endcode
 @see mpfr_ceil()
 @else
 @brief スカラー関数の計算 `ceil(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rceil_r(y, x);
 @endcode
 @see mpfr_ceil()
 @endif
 */
void rceil_r(rmulti *y, rmulti *x)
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
 rtrunc_r(y, x);
 @endcode
 @see mpfr_trunc()
 @else
 @brief スカラー関数の計算 `trunc(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rtrunc_r(y, x);
 @endcode
 @see mpfr_trunc()
 @endif
 */
void rtrunc_r(rmulti *y, rmulti *x)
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
 rintfloor_r(y,x);
 @endcode
 @see mpfr_rint_floor, get_round_mode()
 @else
 @brief y = floor(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rintfloor_r(y,x);
 @endcode
 @see mpfr_rint_floor, get_round_mode()
 @endif
 */
void rintfloor_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_floor(y,x,get_round_mode());
}

/**
 @if en
 @brief y = ceil(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rintceil_r(y,x);
 @endcode
 @see mpfr_rint_ceil, get_round_mode()
 @else
 @brief y = ceil(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rintceil_r(y,x);
 @endcode
 @see mpfr_rint_ceil, get_round_mode()
 @endif
 */
void rintceil_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_ceil(y,x,get_round_mode());
}

/**
 @if en
 @brief y = round(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rintround_r(y,x);
 @endcode
 @see mpfr_rint_round, get_round_mode()
 @else
 @brief y = round(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rintround_r(y,x);
 @endcode
 @see mpfr_rint_round, get_round_mode()
 @endif
 */
void rintround_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_round(y,x,get_round_mode());
}

/**
 @if en
 @brief y = trunc(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rinttrunc_r(y,x);
 @endcode
 @see mpfr_rint_trunc, get_round_mode()
 @else
 @brief y = trunc(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rinttrunc_r(y,x);
 @endcode
 @see mpfr_rint_trunc, get_round_mode()
 @endif
 */
void rinttrunc_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_rint_trunc(y,x,get_round_mode());
}

/**
 @if en
 @brief y = abs(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rabs_r(y,x);
 @endcode
 @see mpfr_abs, get_round_mode()
 @else
 @brief y = abs(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rabs_r(y,x);
 @endcode
 @see mpfr_abs, get_round_mode()
 @endif
 */
void rabs_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(x,y);
  mpfr_abs(y,x,get_round_mode());
}

/**
 @if en
 @brief Accumulate the magnitude `y + |x|`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 radd_abs_r(y, x);
 @endcode
 @see rabs_r(), radd_rr()
 @else
 @brief 絶対値の加算 `y + |x|`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_abs_r(y, x);
 @endcode
 @see rabs_r(), radd_rr()
 @endif
 */
void radd_abs_r(rmulti *y, rmulti *x)
{
  rmulti *a=NULL;
  NULL_EXC2(y,x);
  RAp(a,y);
  rabs_r(a,x);   // a=abs(x)
  radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief y = sqrt(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rsqrt_r(y,x);
 @endcode
 @see mpfr_sqrt, get_round_mode()
 @else
 @brief y = sqrt(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rsqrt_r(y,x);
 @endcode
 @see mpfr_sqrt, get_round_mode()
 @endif
 */
void rsqrt_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sqrt(y,x,get_round_mode());
}

/**
 @if en
 @brief y = exp(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rexp_r(y,x);
 @endcode
 @see mpfr_exp, get_round_mode()
 @else
 @brief y = exp(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rexp_r(y,x);
 @endcode
 @see mpfr_exp, get_round_mode()
 @endif
 */
void rexp_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp(y,x,get_round_mode());
}

/**
 @if en
 @brief y = 2^x.
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rexp2_r(y,x);
 @endcode
 @see mpfr_exp2, get_round_mode()
 @else
 @brief y = 2^x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rexp2_r(y,x);
 @endcode
 @see mpfr_exp2, get_round_mode()
 @endif
 */
void rexp2_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp2(y,x,get_round_mode());
}

/**
 @if en
 @brief y = 10^x.
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rexp10_r(y,x);
 @endcode
 @see mpfr_exp10, get_round_mode()
 @else
 @brief y = 10^x.
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rexp10_r(y,x);
 @endcode
 @see mpfr_exp10, get_round_mode()
 @endif
 */
void rexp10_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_exp10(y,x,get_round_mode());
}

/**
 @if en
 @brief y = log(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rlog_r(y,x);
 @endcode
 @see mpfr_log, get_round_mode()
 @else
 @brief y = log(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rlog_r(y,x);
 @endcode
 @see mpfr_log, get_round_mode()
 @endif
 */
void rlog_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log(y,x,get_round_mode());
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rlog_d(y, x);
 @endcode
 @see rset_d(), mpfr_log(), get_round_mode()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rlog_d(y, x);
 @endcode
 @see rset_d(), mpfr_log(), get_round_mode()
 @endif
 */
void rlog_d(rmulti *y, double x)
{
  rmulti *a=NULL;
  NULL_EXC1(y);
  RAp(a,y);
  rset_d(a,x);
  mpfr_log(y,a,get_round_mode());
  RF(a);
}
/**
 @if en
 @brief y = log2(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rlog2_r(y,x);
 @endcode
 @see mpfr_log2, get_round_mode()
 @else
 @brief y = log2(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rlog2_r(y,x);
 @endcode
 @see mpfr_log2, get_round_mode()
 @endif
 */
void rlog2_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log2(y,x,get_round_mode());
}

/**
 @if en
 @brief y = log10(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rlog10_r(y,x);
 @endcode
 @see mpfr_log10, get_round_mode()
 @else
 @brief y = log10(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rlog10_r(y,x);
 @endcode
 @see mpfr_log10, get_round_mode()
 @endif
 */
void rlog10_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_log10(y,x,get_round_mode());
}

/**
 @if en
 @brief y = sin(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rsin_r(y,x);
 @endcode
 @see mpfr_sin, get_round_mode()
 @else
 @brief y = sin(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rsin_r(y,x);
 @endcode
 @see mpfr_sin, get_round_mode()
 @endif
 */
void rsin_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sin(y,x,get_round_mode());
}

/**
 @if en
 @brief y = cos(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rcos_r(y,x);
 @endcode
 @see mpfr_cos, get_round_mode()
 @else
 @brief y = cos(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rcos_r(y,x);
 @endcode
 @see mpfr_cos, get_round_mode()
 @endif
 */
void rcos_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cos(y,x,get_round_mode());
}

/**
 @if en
 @brief y = tan(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rtan_r(y,x);
 @endcode
 @see mpfr_tan, get_round_mode()
 @else
 @brief y = tan(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rtan_r(y,x);
 @endcode
 @see mpfr_tan, get_round_mode()
 @endif
 */
void rtan_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_tan(y,x,get_round_mode());
}

/**
 @if en
 @brief y = sec(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rsec_r(y,x);
 @endcode
 @see mpfr_sec, get_round_mode()
 @else
 @brief y = sec(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rsec_r(y,x);
 @endcode
 @see mpfr_sec, get_round_mode()
 @endif
 */
void rsec_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sec(y,x,get_round_mode());
}

/**
 @if en
 @brief y = csc(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rcsc_r(y,x);
 @endcode
 @see mpfr_csc, get_round_mode()
 @else
 @brief y = csc(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rcsc_r(y,x);
 @endcode
 @see mpfr_csc, get_round_mode()
 @endif
 */
void rcsc_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_csc(y,x,get_round_mode());
}

/**
 @if en
 @brief y = cot(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rcot_r(y,x);
 @endcode
 @see mpfr_cot, get_round_mode()
 @else
 @brief y = cot(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rcot_r(y,x);
 @endcode
 @see mpfr_cot, get_round_mode()
 @endif
 */
void rcot_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cot(y,x,get_round_mode());
}

/**
 @if en
 @brief y = asin(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rasin_r(y,x);
 @endcode
 @see mpfr_asin, get_round_mode()
 @else
 @brief y = asin(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rasin_r(y,x);
 @endcode
 @see mpfr_asin, get_round_mode()
 @endif
 */
void rasin_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_asin(y,x,get_round_mode());
}

/**
 @if en
 @brief y = acos(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 racos_r(y,x);
 @endcode
 @see mpfr_acos, get_round_mode()
 @else
 @brief y = acos(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 racos_r(y,x);
 @endcode
 @see mpfr_acos, get_round_mode()
 @endif
 */
void racos_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_acos(y,x,get_round_mode());
}

/**
 @if en
 @brief y = atan(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 ratan_r(y,x);
 @endcode
 @see mpfr_atan, get_round_mode()
 @else
 @brief y = atan(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 ratan_r(y,x);
 @endcode
 @see mpfr_atan, get_round_mode()
 @endif
 */
void ratan_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_atan(y,x,get_round_mode());
}

/**
 @if en
 @brief y = sinh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rsinh_r(y,x);
 @endcode
 @see mpfr_sinh, get_round_mode()
 @else
 @brief y = sinh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rsinh_r(y,x);
 @endcode
 @see mpfr_sinh, get_round_mode()
 @endif
 */
void rsinh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_sinh(y,x,get_round_mode());
}

/**
 @if en
 @brief y = cosh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rcosh_r(y,x);
 @endcode
 @see mpfr_cosh, get_round_mode()
 @else
 @brief y = cosh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rcosh_r(y,x);
 @endcode
 @see mpfr_cosh, get_round_mode()
 @endif
 */
void rcosh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_cosh(y,x,get_round_mode());
}

/**
 @if en
 @brief y = tanh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rtanh_r(y,x);
 @endcode
 @see mpfr_tanh, get_round_mode()
 @else
 @brief y = tanh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rtanh_r(y,x);
 @endcode
 @see mpfr_tanh, get_round_mode()
 @endif
 */
void rtanh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_tanh(y,x,get_round_mode());
}

/**
 @if en
 @brief y = asinh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rasinh_r(y,x);
 @endcode
 @see mpfr_asinh, get_round_mode()
 @else
 @brief y = asinh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rasinh_r(y,x);
 @endcode
 @see mpfr_asinh, get_round_mode()
 @endif
 */
void rasinh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_asinh(y,x,get_round_mode());
}

/**
 @if en
 @brief y = acosh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 racosh_r(y,x);
 @endcode
 @see mpfr_acosh, get_round_mode()
 @else
 @brief y = acosh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 racosh_r(y,x);
 @endcode
 @see mpfr_acosh, get_round_mode()
 @endif
 */
void racosh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_acosh(y,x,get_round_mode());
}

/**
 @if en
 @brief y = atanh(x).
 @param[out] y Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 ratanh_r(y,x);
 @endcode
 @see mpfr_atanh, get_round_mode()
 @else
 @brief y = atanh(x).
 @param[out] y 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 ratanh_r(y,x);
 @endcode
 @see mpfr_atanh, get_round_mode()
 @endif
 */
void ratanh_r(rmulti *y, rmulti *x)
{
  NULL_EXC2(y,x);
  mpfr_atanh(y,x,get_round_mode());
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
 radd_rr(z,x,y);
 @endcode
 @see mpfr_add, get_round_mode()
 @else
 @brief z = x + y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 radd_rr(z,x,y);
 @endcode
 @see mpfr_add, get_round_mode()
 @endif
 */
void radd_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_add(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = radd_rr_exact(z, x, y);
 @endcode
 @see rget_exp(), rget_length(), rround(), mpfr_add(), get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = radd_rr_exact(z, x, y);
 @endcode
 @see rget_exp(), rget_length(), rround(), mpfr_add(), get_round_mode()
 @endif
 */
int radd_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int nx0,nx1,ny0,ny1,nz0,nz1,lz,e;
  NULL_EXC3(z,x,y);
  nx0=rget_exp(x);
  ny0=rget_exp(y);
  nx1=rget_exp(x)-rget_length(x)+1;
  ny1=rget_exp(y)-rget_length(y)+1;
  nz0=MAX2(nx0,ny0);
  nz1=MIN2(nx1,ny1);
  lz=nz0-nz1+2;
  rround(z,((lz/GMP_NUMB_BITS)+1)*GMP_NUMB_BITS);  
  if((e=abs(mpfr_add(z,x,y,get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 radd_rd(z, x, y);
 @endcode
 @see mpfr_add_d(), get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_rd(z, x, y);
 @endcode
 @see mpfr_add_d(), get_round_mode()
 @endif
 */
void radd_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_add_d(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 radd_dr(z, x, y);
 @endcode
 @see mpfr_add_d(), get_round_mode()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_dr(z, x, y);
 @endcode
 @see mpfr_add_d(), get_round_mode()
 @endif
 */
void radd_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_add_d(z,y,x,get_round_mode());
}

/**
 @if en
 @brief z = x - y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rsub_rr(z,x,y);
 @endcode
 @see mpfr_sub, get_round_mode()
 @else
 @brief z = x - y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rsub_rr(z,x,y);
 @endcode
 @see mpfr_sub, get_round_mode()
 @endif
 */
void rsub_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_sub(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = rsub_rr_exact(z, x, y);
 @endcode
 @see rget_exp(), rget_length(), rround(), mpfr_sub(), get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = rsub_rr_exact(z, x, y);
 @endcode
 @see rget_exp(), rget_length(), rround(), mpfr_sub(), get_round_mode()
 @endif
 */
int rsub_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  int nx0,nx1,ny0,ny1,nz0,nz1,lz,e;
  NULL_EXC3(z,x,y);
  nx0=rget_exp(x);
  ny0=rget_exp(y);
  nx1=rget_exp(x)-rget_length(x)+1;
  ny1=rget_exp(y)-rget_length(y)+1;
  nz0=MAX2(nx0,ny0);
  nz1=MIN2(nx1,ny1);
  lz=nz0-nz1+2;
  rround(z,((lz/GMP_NUMB_BITS)+1)*GMP_NUMB_BITS);  
  if((e=abs(mpfr_sub(z,x,y,get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rsub_dr(z, x, y);
 @endcode
 @see mpfr_d_sub(), get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rsub_dr(z, x, y);
 @endcode
 @see mpfr_d_sub(), get_round_mode()
 @endif
 */
void rsub_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_d_sub(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rsub_rd(z, x, y);
 @endcode
 @see mpfr_sub_d(), get_round_mode()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rsub_rd(z, x, y);
 @endcode
 @see mpfr_sub_d(), get_round_mode()
 @endif
 */
void rsub_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_sub_d(z,x,y,get_round_mode());
}

/**
 @if en
 @brief z = x * y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rmul_rr(z,x,y);
 @endcode
 @see mpfr_mul, get_round_mode()
 @else
 @brief z = x * y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rmul_rr(z,x,y);
 @endcode
 @see mpfr_mul, get_round_mode()
 @endif
 */
void rmul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_mul(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). Failure path: LIBIS_FAIL.
 @warning May increase the result precision. An inexact arithmetic step triggers LIBIS_FAIL.
 @code{.c}
 int result = rmul_rr_exact(z, x, y);
 @endcode
 @see rget_length(), rround(), mpfr_mul(), get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 異常経路では LIBIS_FAIL を呼ぶ。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = rmul_rr_exact(z, x, y);
 @endcode
 @see rget_length(), rround(), mpfr_mul(), get_round_mode()
 @endif
 */
int rmul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int lx,ly,lz,e=0;
  NULL_EXC3(z,x,y);
  lx=rget_length(x);
  ly=rget_length(y);
  lz=lx+ly;
  rround(z,((lz/GMP_NUMB_BITS)+1)*GMP_NUMB_BITS);
  if((e=abs(mpfr_mul(z,x,y,get_round_mode())))!=0){ ERROR_AT; LIBIS_FAIL(); }
  return e;
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rmul_rd(z, x, y);
 @endcode
 @see mpfr_mul_d(), get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rmul_rd(z, x, y);
 @endcode
 @see mpfr_mul_d(), get_round_mode()
 @endif
 */
void rmul_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_mul_d(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rmul_dr(z, x, y);
 @endcode
 @see mpfr_mul_d(), get_round_mode()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rmul_dr(z, x, y);
 @endcode
 @see mpfr_mul_d(), get_round_mode()
 @endif
 */
void rmul_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_mul_d(z,y,x,get_round_mode());
}

/**
 @if en
 @brief z = x / y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rdiv_rr(z,x,y);
 @endcode
 @see mpfr_div, get_round_mode()
 @else
 @brief z = x / y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rdiv_rr(z,x,y);
 @endcode
 @see mpfr_div, get_round_mode()
 @endif
 */
void rdiv_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_div(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Zero for an exact result.
 @details Use caller-owned initialized objects. Keep writable storage distinct. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 int result = rdiv_rr_rouding_check(z, x, y);
 @endcode
 @see mpfr_div(), get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = rdiv_rr_rouding_check(z, x, y);
 @endcode
 @see mpfr_div(), get_round_mode()
 @endif
 */
int rdiv_rr_rouding_check(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  return abs(mpfr_div(z,x,y,get_round_mode()));
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rdiv_rd(z, x, y);
 @endcode
 @see mpfr_div_d(), get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rdiv_rd(z, x, y);
 @endcode
 @see mpfr_div_d(), get_round_mode()
 @endif
 */
void rdiv_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  mpfr_div_d(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rdiv_dr(z, x, y);
 @endcode
 @see mpfr_d_div(), get_round_mode()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rdiv_dr(z, x, y);
 @endcode
 @see mpfr_d_div(), get_round_mode()
 @endif
 */
void rdiv_dr(rmulti *z, double x, rmulti *y)
{
  NULL_EXC2(z,y);
  mpfr_d_div(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Sum of two absolute values `|x| + |y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 radd_abs_abs_rr(z, x, y);
 @endcode
 @see rset_zero(), radd_abs_r(), rset_r()
 @else
 @brief 絶対値二つの和 `|x| + |y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_abs_abs_rr(z, x, y);
 @endcode
 @see rset_zero(), radd_abs_r(), rset_r()
 @endif
 */
void radd_abs_abs_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  rset_zero(a);
  radd_abs_r(a,x);
  radd_abs_r(a,y);
  rset_r(z,a);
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
 rabs_sub_rr(z, x, y);
 @endcode
 @see rsub_rr(), rabs_r()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rabs_sub_rr(z, x, y);
 @endcode
 @see rsub_rr(), rabs_r()
 @endif
 */
void rabs_sub_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  rsub_rr(z,x,y);
  rabs_r(z,z);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 rabs_sub_rd(z, x, y);
 @endcode
 @see rsub_rd(), rabs_r()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rabs_sub_rd(z, x, y);
 @endcode
 @see rsub_rd(), rabs_r()
 @endif
 */
void rabs_sub_rd(rmulti *z, rmulti *x, double y)
{
  NULL_EXC2(z,x);
  rsub_rd(z,x,y);
  rabs_r(z,z);
}

/**
 @if en
 @brief z = x^y.
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 rpow_rr(z,x,y);
 @endcode
 @see mpfr_pow, get_round_mode()
 @else
 @brief z = x^y.
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 rpow_rr(z,x,y);
 @endcode
 @see mpfr_pow, get_round_mode()
 @endif
 */
void rpow_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_pow(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 rpow_rd(z, x, y);
 @endcode
 @see rset_d(), rpow_rr()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rpow_rd(z, x, y);
 @endcode
 @see rset_d(), rpow_rr()
 @endif
 */
void rpow_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  RAp(a,z);
  rset_d(a,y);
  rpow_rr(z,x,a); // z=x^y
  RF(a);
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 rpow_dr(z, x, y);
 @endcode
 @see rset_d(), rpow_rr()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rpow_dr(z, x, y);
 @endcode
 @see rset_d(), rpow_rr()
 @endif
 */
void rpow_dr(rmulti *z, double  x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,y);
  RAp(a,z);
  rset_d(a,x);
  rpow_rr(z,a,y); // z=x^y
  RF(a);
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rpow_ri(z, x, y);
 @endcode
 @see mpfr_pow_si(), get_round_mode()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rpow_ri(z, x, y);
 @endcode
 @see mpfr_pow_si(), get_round_mode()
 @endif
 */
void rpow_ri(rmulti *z, rmulti *x, int y)
{
  NULL_EXC2(z,x);
  mpfr_pow_si(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Product `x * 2^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rmul_2exp(y, x, n);
 @endcode
 @see mpfr_mul_2exp(), get_round_mode(), mpfr_div_2exp()
 @else
 @brief 積 `x * 2^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rmul_2exp(y, x, n);
 @endcode
 @see mpfr_mul_2exp(), get_round_mode(), mpfr_div_2exp()
 @endif
 */
void rmul_2exp(rmulti *y, rmulti *x, int n)
{
  NULL_EXC2(x,y);
  if(n>=0){ mpfr_mul_2exp(y,x,n,get_round_mode()); }
  else    { mpfr_div_2exp(y,x,-n,get_round_mode()); }
}

/**
 @if en
 @brief Quotient `x / 2^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: get_round_mode(). NULL_EXC checks the designated pointers.
 @code{.c}
 rdiv_2exp(y, x, n);
 @endcode
 @see mpfr_div_2exp(), get_round_mode(), mpfr_mul_2exp()
 @else
 @brief 商 `x / 2^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは get_round_mode()。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rdiv_2exp(y, x, n);
 @endcode
 @see mpfr_div_2exp(), get_round_mode(), mpfr_mul_2exp()
 @endif
 */
void rdiv_2exp(rmulti *y, rmulti *x, int n)
{
  NULL_EXC2(x,y);
  if(n>=0){ mpfr_div_2exp(y,x,n,get_round_mode()); }
  else    { mpfr_mul_2exp(y,x,-n,get_round_mode()); }
}

/**
 @if en
 @brief z = atan2(x, y).
 @param[out] z Initialized destination. Its precision determines rounding.
 @param[in] x Initialized real operand.
 @param[in] y Initialized real operand.
 @details Caller retains all scalars. In-place operation is allowed. NULL invokes LIBIS_FAIL. No return value.
 @code{.c}
 ratan2_rr(z,x,y);
 @endcode
 @see mpfr_atan2, get_round_mode()
 @else
 @brief z = atan2(x, y).
 @param[out] z 初期化済みの出力先。この変数の精度で丸める。
 @param[in] x 初期化済みの実数。
 @param[in] y 初期化済みの実数。
 @details 全変数は呼出側が所有する。入力への上書き可。NULL は LIBIS_FAIL を呼ぶ。戻り値なし。
 @code{.c}
 ratan2_rr(z,x,y);
 @endcode
 @see mpfr_atan2, get_round_mode()
 @endif
 */
void ratan2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  NULL_EXC3(z,x,y);
  mpfr_atan2(z,x,y,get_round_mode());
}

/**
 @if en
 @brief Select the larger operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rmax2_rr(z, x, y);
 @endcode
 @see ge_rr(), rset_r()
 @else
 @brief 大きい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rmax2_rr(z, x, y);
 @endcode
 @see ge_rr(), rset_r()
 @endif
 */
void rmax2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  if(ge_rr(x,y)){ rset_r(z,x); }
  else          { rset_r(z,y); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rmin2_rr(z, x, y);
 @endcode
 @see le_rr(), rset_r()
 @else
 @brief 小さい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rmin2_rr(z, x, y);
 @endcode
 @see le_rr(), rset_r()
 @endif
 */
void rmin2_rr(rmulti *z, rmulti *x, rmulti *y)
{
  if(le_rr(x,y)){ rset_r(z,x); }
  else          { rset_r(z,y); }
}

/**
 @if en
 @brief Select the larger operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDU.
 @code{.c}
 rmax2_up(z, x, y);
 @endcode
 @see gt_rr(), mpfr_set()
 @else
 @brief 大きい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDU。
 @code{.c}
 rmax2_up(z, x, y);
 @endcode
 @see gt_rr(), mpfr_set()
 @endif
 */
void rmax2_up(rmulti *z, rmulti *x, rmulti *y)
{
  if(gt_rr(x,y)){ mpfr_set(z,x,MPFR_RNDU); }
  else        { mpfr_set(z,y,MPFR_RNDU); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD.
 @code{.c}
 rmin2_down(z, x, y);
 @endcode
 @see lt_rr(), mpfr_set()
 @else
 @brief 小さい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD。
 @code{.c}
 rmin2_down(z, x, y);
 @endcode
 @see lt_rr(), mpfr_set()
 @endif
 */
void rmin2_down(rmulti *z, rmulti *x, rmulti *y)
{
  if(lt_rr(x,y)){ mpfr_set(z,x,MPFR_RNDD); }
  else        { mpfr_set(z,y,MPFR_RNDD); }
}

/**
 @if en
 @brief Decimal digit adjustment.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rtrunc10_r(y, x, digits);
 @endcode
 @see rabs_r(), rlog10_r(), rfloor_r(), rsub_rd(), rexp10_r()
 @else
 @brief 十進桁数の調整。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rtrunc10_r(y, x, digits);
 @endcode
 @see rabs_r(), rlog10_r(), rfloor_r(), rsub_rd(), rexp10_r()
 @endif
 */
void rtrunc10_r(rmulti *y, rmulti *x, int digits)
{
  rmulti *a=NULL;
  NULL_EXC2(y,x);
  RAp(a,y);
  // a=10^(floor(log10(abs(x)))-(digits-1))
  rabs_r(a,x); rlog10_r(a,a); rfloor_r(a,a); rsub_rd(a,a,digits-1); rexp10_r(a,a);
  // y=fix(x/a)*a
  rdiv_rr(y,x,a); rinttrunc_r(y,y); rmul_rr(y,y,a);
  RF(a);
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rtrunc2_r(y, x, digits);
 @endcode
 @see rabs_r(), rlog2_r(), rfloor_r(), rsub_rd(), rexp2_r()
 @else
 @brief 二進桁数の調整。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rtrunc2_r(y, x, digits);
 @endcode
 @see rabs_r(), rlog2_r(), rfloor_r(), rsub_rd(), rexp2_r()
 @endif
 */
void rtrunc2_r(rmulti *y, rmulti *x, int digits)
{
  rmulti *a=NULL;
  NULL_EXC2(y,x);
  RAp(a,y);
  // a=2^(floor(log2(abs(x)))-(digits-1))
  rabs_r(a,x); rlog2_r(a,a); rfloor_r(a,a); rsub_rd(a,a,digits-1); rexp2_r(a,a);
  // y=fix(x/a)*a
  rdiv_rr(y,x,a); rinttrunc_r(y,y); rmul_rr(y,y,a);
  RF(a);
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
 radd_mul_rr(z, x, y);
 @endcode
 @see rmul_rr(), radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_mul_rr(z, x, y);
 @endcode
 @see rmul_rr(), radd_rr()
 @endif
 */
void radd_mul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  rmul_rr(a,x,y); // a=x*y
  radd_rr(z,z,a); // z=z+x*y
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
 int result = radd_mul_rr_exact(z, x, y);
 @endcode
 @see rmul_rr_exact(), radd_rr_exact()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = radd_mul_rr_exact(z, x, y);
 @endcode
 @see rmul_rr_exact(), radd_rr_exact()
 @endif
 */
int radd_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e=0;
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  e+=rmul_rr_exact(a,x,y); // a=x*y
  e+=radd_rr_exact(z,z,a); // z=z+x*y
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
 radd_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see rmul_rr(), radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 radd_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see rmul_rr(), radd_rr()
 @endif
 */
void radd_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws)
{
  NULL_EXC3(z,x,y);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in radd_mul_ws().\n",n_rws); }
  rmul_rr(rws[0],x,y); // rws[0]=x*y
  radd_rr(z,z,rws[0]); // z=z+x*y
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 radd_mul_rd(z, x, y);
 @endcode
 @see rmul_rd(), radd_rr()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_mul_rd(z, x, y);
 @endcode
 @see rmul_rd(), radd_rr()
 @endif
 */
void radd_mul_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  RAp(a,z);
  rmul_rd(a,x,y); // a=x*y
  radd_rr(z,z,a);   // z=z+x*y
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
 rsub_mul_rr(z, x, y);
 @endcode
 @see rmul_rr(), rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rsub_mul_rr(z, x, y);
 @endcode
 @see rmul_rr(), rsub_rr()
 @endif
 */
void rsub_mul_rr(rmulti *z, rmulti *x, rmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  rmul_rr(a,x,y); // a=x*y
  rsub_rr(z,z,a); // z=z-x*y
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
 int result = rsub_mul_rr_exact(z, x, y);
 @endcode
 @see rmul_rr_exact(), rsub_rr_exact()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 正確なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @warning 出力精度を引き上げる場合がある。演算が不正確なら LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = rsub_mul_rr_exact(z, x, y);
 @endcode
 @see rmul_rr_exact(), rsub_rr_exact()
 @endif
 */
int rsub_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y)
{
  int e=0;
  rmulti *a=NULL;
  NULL_EXC3(z,x,y);
  RAp(a,z);
  e+=rmul_rr_exact(a,x,y); // a=x*y
  e+=rsub_rr_exact(z,z,a); // z=z-x*y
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
 rsub_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see rmul_rr(), rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rsub_mul_rr_ws(z, x, y, n_rws, rws);
 @endcode
 @see rmul_rr(), rsub_rr()
 @endif
 */
void rsub_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws)
{
  NULL_EXC3(z,x,y);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in rsub_mul_ws().\n",n_rws); }
  rmul_rr(rws[0],x,y); // a=x*y
  rsub_rr(z,z,rws[0]); // z=z-x*y
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 rsub_mul_rd(z, x, y);
 @endcode
 @see rmul_rd(), rsub_rr()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rsub_mul_rd(z, x, y);
 @endcode
 @see rmul_rd(), rsub_rr()
 @endif
 */
void rsub_mul_rd(rmulti *z, rmulti *x, double y)
{
  rmulti *a=NULL;
  NULL_EXC2(z,x);
  RAp(a,z);
  rmul_rd(a,x,y); // a=x*y
  rsub_rr(z,z,a);   // z=z-x*y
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
 radd_abs_abs_abs(z, x0, x1, x2);
 @endcode
 @see rset_zero(), radd_abs_r(), rset_r()
 @else
 @brief 絶対値三つの和 `|x0| + |x1| + |x2|`。
 @param[out] z 結果の格納先。
 @param[in] x0 入力値。
 @param[in] x1 入力値。
 @param[in] x2 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 radd_abs_abs_abs(z, x0, x1, x2);
 @endcode
 @see rset_zero(), radd_abs_r(), rset_r()
 @endif
 */
void radd_abs_abs_abs(rmulti *z, rmulti *x0, rmulti *x1, rmulti *x2)
{
  rmulti *a=NULL;
  NULL_EXC4(z,x0,x1,x2);
  RAp(a,z);
  rset_zero(a);
  radd_abs_r(a,x0);
  radd_abs_r(a,x1);
  radd_abs_r(a,x2);
  rset_r(z,a);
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
 int result = cmp_rr(x, y);
 @endcode
 @see mpfr_cmp()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_rr(x, y);
 @endcode
 @see mpfr_cmp()
 @endif
 */
int cmp_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return (+mpfr_cmp  (x,y));}
/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = cmp_dr(x, y);
 @endcode
 @see mpfr_cmp_d()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_dr(x, y);
 @endcode
 @see mpfr_cmp_d()
 @endif
 */
int cmp_dr(double  x, rmulti *y) { NULL_EXC1(y);   return (-mpfr_cmp_d(y,x));}
/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = cmp_rd(x, y);
 @endcode
 @see mpfr_cmp_d()
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_rd(x, y);
 @endcode
 @see mpfr_cmp_d()
 @endif
 */
int cmp_rd(rmulti *x, double  y) { NULL_EXC1(x);   return (+mpfr_cmp_d(x,y));}
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int eq_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int eq_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int eq_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int ne_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int ne_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int ne_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int gt_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int gt_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int gt_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int ge_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int ge_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int ge_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int lt_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int lt_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int lt_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_rr(x, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 判定式は `(!ris_nan(x)&&!ris_nan(y)&&cmp_rr(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_rr(x, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int le_rr(rmulti *x, rmulti *y)  { NULL_EXC2(x,y); return (!ris_nan(x) && !ris_nan(y) && cmp_rr(x,y)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_dr(x, y);
 @endcode
 @see cmp_dr()
 @else
 @brief 判定式は `(!dis_nan(x)&&!ris_nan(y)&&cmp_dr(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_dr(x, y);
 @endcode
 @see cmp_dr()
 @endif
 */
int le_dr(double  x, rmulti *y)  { NULL_EXC1(y);   return (!dis_nan(x) && !ris_nan(y) && cmp_dr(x,y)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_rd(x, y);
 @endcode
 @see cmp_rd()
 @else
 @brief 判定式は `(!ris_nan(x)&&!dis_nan(y)&&cmp_rd(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_rd(x, y);
 @endcode
 @see cmp_rd()
 @endif
 */
int le_rd(rmulti *x, double  y)  { NULL_EXC1(x);   return (!ris_nan(x) && !dis_nan(y) && cmp_rd(x,y)<=0); }

/**
 @if en
 @brief Three-way comparison `|x| vs |y|`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = cmp_abs_rr(x, y);
 @endcode
 @see rabs_r(), cmp_rr()
 @else
 @brief 三方向比較 `|x| vs |y|`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_abs_rr(x, y);
 @endcode
 @see rabs_r(), cmp_rr()
 @endif
 */
int cmp_abs_rr(rmulti *x, rmulti *y)
{
  int value;  
  rmulti *ax=NULL,*ay=NULL;
  NULL_EXC2(x,y);
  RAp(ax,x); RAp(ay,y);
  rabs_r(ax,x); rabs_r(ay,y);
  value=cmp_rr(ax,ay);
  RF(ax); RF(ay);
  return value;
}

/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @endif
 */
int eq_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return ris_number(x) && ris_number(y) && cmp_abs_rr(x,y)==0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @endif
 */
int gt_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return ris_number(x) && ris_number(y) && cmp_abs_rr(x,y)>0;  }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @endif
 */
int ge_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return ris_number(x) && ris_number(y) && cmp_abs_rr(x,y)>=0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @endif
 */
int lt_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return ris_number(x) && ris_number(y) && cmp_abs_rr(x,y)<0;  }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare absolute values at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&cmp_abs_rr(x,y)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_abs_rr(x, y);
 @endcode
 @see cmp_abs_rr()
 @endif
 */
int le_abs_rr(rmulti *x, rmulti *y) { NULL_EXC2(x,y); return ris_number(x) && ris_number(y) && cmp_abs_rr(x,y)<=0; }

/**
 @if en
 @brief Three-way comparison `|x-y| vs z`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] z Operand z.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = cmp_dist_rrr(x, y, z);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_sub_rr(), cmp_rr()
 @else
 @brief 三方向比較 `|x-y| vs z`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] z 被演算数 z。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_dist_rrr(x, y, z);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_sub_rr(), cmp_rr()
 @endif
 */
int cmp_dist_rrr(rmulti *x, rmulti *y, rmulti *z)
{
  rmulti *a=NULL;
  int value;
  NULL_EXC3(x,y,z);
  a=rallocate_prec(MAX2(rget_prec(x),rget_prec(y)));
  rabs_sub_rr(a,x,y);
  value=cmp_rr(a,z);
  RF(a);
  return value;
}

/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @endif
 */
int eq_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return ris_number(x) && ris_number(y) && ris_number(z) && cmp_dist_rrr(x,y,z)==0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @endif
 */
int ge_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return ris_number(x) && ris_number(y) && ris_number(z) && cmp_dist_rrr(x,y,z)>=0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @endif
 */
int gt_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return ris_number(x) && ris_number(y) && ris_number(z) && cmp_dist_rrr(x,y,z)> 0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @endif
 */
int le_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return ris_number(x) && ris_number(y) && ris_number(z) && cmp_dist_rrr(x,y,z)<=0; }
/**
 @if en
 @brief Test `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the larger input precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @else
 @brief 判定式は `ris_number(x)&&ris_number(y)&&ris_number(z)&&cmp_dist_rrr(x,y,z)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx と y の高い方の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_dist_rrr(x, y, z);
 @endcode
 @see cmp_dist_rrr()
 @endif
 */
int lt_dist_rrr(rmulti *x, rmulti *y, rmulti *z){ NULL_EXC3(x,y,z); return ris_number(x) && ris_number(y) && ris_number(z) && cmp_dist_rrr(x,y,z)< 0; }

/**
 @if en
 @brief Three-way comparison `|x-y| vs z`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] z Operand z.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 int result = cmp_dist_rdd(x, y, z);
 @endcode
 @see rabs_sub_rd(), cmp_rd()
 @else
 @brief 三方向比較 `|x-y| vs z`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] z 被演算数 z。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 int result = cmp_dist_rdd(x, y, z);
 @endcode
 @see rabs_sub_rd(), cmp_rd()
 @endif
 */
int cmp_dist_rdd(rmulti *x, double y, double z)
{
  rmulti *a=NULL;
  int value;
  NULL_EXC1(x);
  RAp(a,x);
  rabs_sub_rd(a,x,y);
  value=cmp_rd(a,z);
  RF(a);
  return value;
}

/**
 @if en
 @brief Test `ris_number(x)&&cmp_dist_rdd(x,y,z)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @else
 @brief 判定式は `ris_number(x)&&cmp_dist_rdd(x,y,z)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @endif
 */
int eq_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return ris_number(x) && cmp_dist_rdd(x,y,z)==0; }
/**
 @if en
 @brief Test `ris_number(x)&&cmp_dist_rdd(x,y,z)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @else
 @brief 判定式は `ris_number(x)&&cmp_dist_rdd(x,y,z)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @endif
 */
int ge_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return ris_number(x) && cmp_dist_rdd(x,y,z)>=0; }
/**
 @if en
 @brief Test `ris_number(x)&&cmp_dist_rdd(x,y,z)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @else
 @brief 判定式は `ris_number(x)&&cmp_dist_rdd(x,y,z)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @endif
 */
int gt_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return ris_number(x) && cmp_dist_rdd(x,y,z)> 0; }
/**
 @if en
 @brief Test `ris_number(x)&&cmp_dist_rdd(x,y,z)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @else
 @brief 判定式は `ris_number(x)&&cmp_dist_rdd(x,y,z)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @endif
 */
int le_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return ris_number(x) && cmp_dist_rdd(x,y,z)<=0; }
/**
 @if en
 @brief Test `ris_number(x)&&cmp_dist_rdd(x,y,z)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @param[in] z Distance threshold.
 @return 1 when true, 0 otherwise.
 @details Compare |x-y| with z after rounding the difference at the precision of x. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @else
 @brief 判定式は `ris_number(x)&&cmp_dist_rdd(x,y,z)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @param[in] z 距離のしきい値。
 @return 真なら 1、偽なら 0。
 @details 差をx の精度で丸め、絶対値を z と比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_dist_rdd(x, y, z);
 @endcode
 @see cmp_dist_rdd()
 @endif
 */
int lt_dist_rdd(rmulti *x, double y, double z){ NULL_EXC1(x); return ris_number(x) && cmp_dist_rdd(x,y,z)< 0; }

/** @} */

//////////////////////////////////////////////////////////////////

//EOF
