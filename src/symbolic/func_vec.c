/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_rmat.h"
#include"is_cmat.h"
#include"is_rsolve.h"
#include"is_csolve.h"

#define FR(F) func_retain(F)


////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: rows.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `func_rmat_rows(f)`, `func_cmat_rows(f)`.
 @code{.c}
 int result = func_rows(f);
 @endcode
 @see func_is()
 @else
 @brief 数式処理の行数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_rmat_rows(f)`, `func_cmat_rows(f)`。
 @code{.c}
 int result = func_rows(f);
 @endcode
 @see func_is()
 @endif
 */
int func_rows(func_t *f)
{
  if(func_is(f,"rmat")){ return func_rmat_rows(f); }
  else if(func_is(f,"cmat")){ return func_cmat_rows(f); }
  else{ FUNC_ERROR_ARG1("func_rows",f); }
}

/**
 @if en
 @brief Symbolic expressions: cols.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `func_rmat_cols(f)`, `func_cmat_cols(f)`.
 @code{.c}
 int result = func_cols(f);
 @endcode
 @see func_is()
 @else
 @brief 数式処理の列数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_rmat_cols(f)`, `func_cmat_cols(f)`。
 @code{.c}
 int result = func_cols(f);
 @endcode
 @see func_is()
 @endif
 */
int func_cols(func_t *f)
{
  if(func_is(f,"rmat")){ return func_rmat_cols(f); }
  else if(func_is(f,"cmat")){ return func_cmat_cols(f); }
  else{ FUNC_ERROR_ARG1("func_cols",f); }
}

////////////////////////////////////////////

/**
 @if en
 @brief Test for rvec.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = func_is_rvec(f);
 @endcode
 @see func_vec.c
 @else
 @brief 実ベクトルかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = func_is_rvec(f);
 @endcode
 @see func_vec.c
 @endif
 */
int func_is_rvec(func_t *f){ return func_is(f,"rvec"); }
/**
 @if en
 @brief Test for cvec.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = func_is_cvec(f);
 @endcode
 @see func_vec.c
 @else
 @brief 複素ベクトルかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = func_is_cvec(f);
 @endcode
 @see func_vec.c
 @endif
 */
int func_is_cvec(func_t *f){ return func_is(f,"cvec"); }
/**
 @if en
 @brief Symbolic expressions: in vec.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(func_is_rvec(f)||func_is_cvec(f))`.
 @code{.c}
 int result = func_in_vec(f);
 @endcode
 @see func_is_rvec(), func_is_cvec()
 @else
 @brief 数式処理の型変換可否・ベクトル。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(func_is_rvec(f)||func_is_cvec(f))`。
 @code{.c}
 int result = func_in_vec(f);
 @endcode
 @see func_is_rvec(), func_is_cvec()
 @endif
 */
int func_in_vec(func_t *f){ return (func_is_rvec(f) || func_is_cvec(f)); }
/**
 @if en
 @brief Test for rmat.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = func_is_rmat(f);
 @endcode
 @see func_vec.c
 @else
 @brief 実行列かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = func_is_rmat(f);
 @endcode
 @see func_vec.c
 @endif
 */
int func_is_rmat(func_t *f){ return func_is(f,"rmat"); }
/**
 @if en
 @brief Test for cmat.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = func_is_cmat(f);
 @endcode
 @see func_vec.c
 @else
 @brief 複素行列かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = func_is_cmat(f);
 @endcode
 @see func_vec.c
 @endif
 */
int func_is_cmat(func_t *f){ return func_is(f,"cmat"); }
/**
 @if en
 @brief Symbolic expressions: in mat.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(func_is_rmat(f)||func_is_cmat(f))`.
 @code{.c}
 int result = func_in_mat(f);
 @endcode
 @see func_is_rmat(), func_is_cmat()
 @else
 @brief 数式処理の型変換可否・行列。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(func_is_rmat(f)||func_is_cmat(f))`。
 @code{.c}
 int result = func_in_mat(f);
 @endcode
 @see func_is_rmat(), func_is_cmat()
 @endif
 */
int func_in_mat(func_t *f){ return (func_is_rmat(f) || func_is_cmat(f)); }

////////////////////////////////////////////


#define FRV(f) (f)->p.rvec->x
#define FCV(f) (f)->p.cvec->x
#define FRS(f) func_rvec_size(f)
#define FCS(f) func_cvec_size(f)

/**
 @if en
 @brief Evaluate `f1 + f2` (vec add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_vec_add(f1, f2);
 @endcode
 @see func_is(), func_rvec(), rvec_add_rvec_rvec(), func_cvec(), cvec_add_cvec_rvec()
 @else
 @brief `f1 + f2` を計算（ベクトル・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_vec_add(f1, f2);
 @endcode
 @see func_is(), func_rvec(), rvec_add_rvec_rvec(), func_cvec(), cvec_add_cvec_rvec()
 @endif
 */
func_t *func_vec_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_is(f1,"rvec") && func_is(f2,"rvec") && FRS(f1)==FRS(f2)){ f=func_rvec(FRS(f1)); rvec_add_rvec_rvec  (FRS(f),FRV(f),FRV(f1),FRV(f2)); }
  else if(func_is(f1,"rvec") && func_is(f2,"cvec") && FRS(f1)==FCS(f2)){ f=func_cvec(FRS(f1)); cvec_add_cvec_rvec(FCS(f),FCV(f),FCV(f2),FRV(f1)); }
  else if(func_is(f1,"cvec") && func_is(f2,"rvec") && FCS(f1)==FRS(f2)){ f=func_cvec(FCS(f1)); cvec_add_cvec_rvec(FCS(f),FCV(f),FCV(f1),FRV(f2)); }
  else if(func_is(f1,"cvec") && func_is(f2,"cvec") && FCS(f1)==FCS(f2)){ f=func_cvec(FCS(f1)); cvec_add_cvec_cvec  (FCS(f),FCV(f),FCV(f1),FCV(f2)); }
  else { FUNC_ERROR_ARG2("func_vec_add",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

/**
 @if en
 @brief Evaluate `f1 - f2` (vec sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_vec_sub(f1, f2);
 @endcode
 @see func_is(), func_rvec(), rvec_sub_rvec_rvec(), func_cvec(), cvec_sub_rvec_cvec()
 @else
 @brief `f1 - f2` を計算（ベクトル・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_vec_sub(f1, f2);
 @endcode
 @see func_is(), func_rvec(), rvec_sub_rvec_rvec(), func_cvec(), cvec_sub_rvec_cvec()
 @endif
 */
func_t *func_vec_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_is(f1,"rvec") && func_is(f2,"rvec") && FRS(f1)==FRS(f2)){ f=func_rvec(FRS(f1)); rvec_sub_rvec_rvec   (FRS(f),FRV(f),FRV(f1),FRV(f2)); }
  else if(func_is(f1,"rvec") && func_is(f2,"cvec") && FRS(f1)==FCS(f2)){ f=func_cvec(FRS(f1)); cvec_sub_rvec_cvec(FCS(f),FCV(f),FRV(f1),FCV(f2)); }
  else if(func_is(f1,"cvec") && func_is(f2,"rvec") && FCS(f1)==FRS(f2)){ f=func_cvec(FCS(f1)); cvec_sub_cvec_rvec(FCS(f),FCV(f),FCV(f1),FRV(f2)); }
  else if(func_is(f1,"cvec") && func_is(f2,"cvec") && FCS(f1)==FCS(f2)){ f=func_cvec(FCS(f1)); cvec_sub_cvec_cvec   (FCS(f),FCV(f),FCV(f1),FCV(f2)); }
  else { FUNC_ERROR_ARG2("func_vec_sub",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

////////////////////////////////////////////////////////////////////////////////////////////////

#define FRR(f) f->p.rmat->m
#define FCR(f) func_cmat_rows(f)
#define FRC(f) f->p.rmat->n
#define FCC(f) func_cmat_cols(f)
#define FRD(f) f->p.rmat->LD
#define FCD(f) func_cmat_ld(f)
#define FRM(f) f->p.rmat->A
#define FCM(f) func_cmat_p(f)

/**
 @if en
 @brief Evaluate `f1 + f2` (mat add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_mat_add(f1, f2);
 @endcode
 @see func_is(), func_rmat(), rmat_add_rmat_rmat(), func_cmat(), cmat_add_cmat_rmat()
 @else
 @brief `f1 + f2` を計算（行列・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_mat_add(f1, f2);
 @endcode
 @see func_is(), func_rmat(), rmat_add_rmat_rmat(), func_cmat(), cmat_add_cmat_rmat()
 @endif
 */
func_t *func_mat_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_is(f1,"rmat") && func_is(f2,"rmat") && FRR(f1)==FRR(f2) && FRC(f1)==FRC(f2)){ f=func_rmat(FRR(f1),FRC(f1)); rmat_add_rmat_rmat     (FRR(f),FRC(f),FRM(f),FRD(f),FRM(f1),FRD(f1),FRM(f2),FRD(f2)); }
  else if(func_is(f1,"rmat") && func_is(f2,"cmat") && FRR(f1)==FCR(f2) && FRC(f1)==FCC(f2)){ f=func_cmat(FRR(f1),FRC(f1)); cmat_add_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f2),FCD(f2),FRM(f1),FRD(f1)); }
  else if(func_is(f1,"cmat") && func_is(f2,"rmat") && FCR(f1)==FRR(f2) && FCC(f1)==FRC(f2)){ f=func_cmat(FCR(f1),FCC(f1)); cmat_add_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FRM(f2),FRD(f2)); }
  else if(func_is(f1,"cmat") && func_is(f2,"cmat") && FCR(f1)==FCR(f2) && FCC(f1)==FCC(f2)){ f=func_cmat(FCR(f1),FCC(f1)); cmat_add_cmat_cmat     (FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FCM(f2),FCD(f2)); }
  else { FUNC_ERROR_ARG2("func_mat_add",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

/**
 @if en
 @brief Evaluate `f1 - f2` (mat sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_mat_sub(f1, f2);
 @endcode
 @see func_is(), func_rmat(), rmat_sub_rmat_rmat(), func_cmat(), cmat_sub_rmat_cmat()
 @else
 @brief `f1 - f2` を計算（行列・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_mat_sub(f1, f2);
 @endcode
 @see func_is(), func_rmat(), rmat_sub_rmat_rmat(), func_cmat(), cmat_sub_rmat_cmat()
 @endif
 */
func_t *func_mat_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (func_is(f1,"rmat") && func_is(f2,"rmat") && FRR(f1)==FRR(f2) && FRC(f1)==FRC(f2)){ f=func_rmat(FRR(f1),FRC(f1)); rmat_sub_rmat_rmat      (FRR(f),FRC(f),FRM(f),FRD(f),FRM(f1),FRD(f1),FRM(f2),FRD(f2)); }
  else if(func_is(f1,"rmat") && func_is(f2,"cmat") && FRR(f1)==FCR(f2) && FRC(f1)==FCC(f2)){ f=func_cmat(FRR(f1),FRC(f1)); cmat_sub_rmat_cmat(FCR(f),FCC(f),FCM(f),FCD(f),FRM(f1),FRD(f1),FCM(f2),FCD(f2)); }
  else if(func_is(f1,"cmat") && func_is(f2,"rmat") && FCR(f1)==FRR(f2) && FCC(f1)==FRC(f2)){ f=func_cmat(FCR(f1),FCC(f1)); cmat_sub_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FRM(f2),FRD(f2)); }
  else if(func_is(f1,"cmat") && func_is(f2,"cmat") && FCR(f1)==FCR(f2) && FCC(f1)==FCC(f2)){ f=func_cmat(FCR(f1),FCC(f1)); cmat_sub_cmat_cmat      (FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FCM(f2),FCD(f2)); }
  else { FUNC_ERROR_ARG2("func_mat_sub",f1,f2); }
  f1=func_del(f1);
  f2=func_del(f2);
  return f;
}

//EOF
