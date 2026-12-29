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

#define FR(F) libis_func_retain(F)


////////////////////////////////////////////

/**
 @if en
 @brief Return the number of rows of a real or complex matrix.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_rows(f);
 @endcode
 @see libis_func_is()
 @else
 @brief 実行列または複素行列の行数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_rows(f);
 @endcode
 @see libis_func_is()
 @endif
 */
int libis_func_rows(func_t *f)
{
  if(libis_func_is(f,"rmat")){ return libis_func_rmat_rows(f); }
  else if(libis_func_is(f,"cmat")){ return libis_func_cmat_rows(f); }
  else{ FUNC_ERROR_ARG1("libis_func_rows",f); }
}

/**
 @if en
 @brief Return the number of columns of a real or complex matrix.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_cols(f);
 @endcode
 @see libis_func_is()
 @else
 @brief 実行列または複素行列の列数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_cols(f);
 @endcode
 @see libis_func_is()
 @endif
 */
int libis_func_cols(func_t *f)
{
  if(libis_func_is(f,"rmat")){ return libis_func_rmat_cols(f); }
  else if(libis_func_is(f,"cmat")){ return libis_func_cmat_cols(f); }
  else{ FUNC_ERROR_ARG1("libis_func_cols",f); }
}

////////////////////////////////////////////

/**
 @if en
 @brief Test for rvec.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = libis_func_is_rvec(f);
 @endcode
 @see func_vec.c
 @else
 @brief 実ベクトルかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = libis_func_is_rvec(f);
 @endcode
 @see func_vec.c
 @endif
 */
int libis_func_is_rvec(func_t *f){ return libis_func_is(f,"rvec"); }
/**
 @if en
 @brief Test for cvec.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = libis_func_is_cvec(f);
 @endcode
 @see func_vec.c
 @else
 @brief 複素ベクトルかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = libis_func_is_cvec(f);
 @endcode
 @see func_vec.c
 @endif
 */
int libis_func_is_cvec(func_t *f){ return libis_func_is(f,"cvec"); }
/**
 @if en
 @brief Test for a real or complex vector.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_in_vec(f);
 @endcode
 @see libis_func_is_rvec(), libis_func_is_cvec()
 @else
 @brief 実ベクトルまたは複素ベクトルかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_in_vec(f);
 @endcode
 @see libis_func_is_rvec(), libis_func_is_cvec()
 @endif
 */
int libis_func_in_vec(func_t *f){ return (libis_func_is_rvec(f) || libis_func_is_cvec(f)); }
/**
 @if en
 @brief Test for rmat.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = libis_func_is_rmat(f);
 @endcode
 @see func_vec.c
 @else
 @brief 実行列かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = libis_func_is_rmat(f);
 @endcode
 @see func_vec.c
 @endif
 */
int libis_func_is_rmat(func_t *f){ return libis_func_is(f,"rmat"); }
/**
 @if en
 @brief Test for cmat.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = libis_func_is_cmat(f);
 @endcode
 @see func_vec.c
 @else
 @brief 複素行列かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = libis_func_is_cmat(f);
 @endcode
 @see func_vec.c
 @endif
 */
int libis_func_is_cmat(func_t *f){ return libis_func_is(f,"cmat"); }
/**
 @if en
 @brief Test for a real or complex matrix.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_in_mat(f);
 @endcode
 @see libis_func_is_rmat(), libis_func_is_cmat()
 @else
 @brief 実行列または複素行列かを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_in_mat(f);
 @endcode
 @see libis_func_is_rmat(), libis_func_is_cmat()
 @endif
 */
int libis_func_in_mat(func_t *f){ return (libis_func_is_rmat(f) || libis_func_is_cmat(f)); }

////////////////////////////////////////////


#define FRV(f) (f)->p.rvec->x
#define FCV(f) (f)->p.cvec->x
#define FRS(f) libis_func_rvec_size(f)
#define FCS(f) libis_func_cvec_size(f)

/**
 @if en
 @brief Compute `f1 + f2` for two real or complex vectors of the same size. The result is real only when both inputs are real.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_vec_add(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rvec(), libis_rvec_add_rvec_rvec(), libis_func_cvec(), libis_cvec_add_cvec_rvec()
 @else
 @brief 同じ大きさの実または複素ベクトルについて `f1 + f2` を計算する。両方が実数型のときだけ実数型の結果を返す。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_vec_add(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rvec(), libis_rvec_add_rvec_rvec(), libis_func_cvec(), libis_cvec_add_cvec_rvec()
 @endif
 */
func_t *libis_func_vec_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_is(f1,"rvec") && libis_func_is(f2,"rvec") && FRS(f1)==FRS(f2)){ f=libis_func_rvec(FRS(f1)); libis_rvec_add_rvec_rvec  (FRS(f),FRV(f),FRV(f1),FRV(f2)); }
  else if(libis_func_is(f1,"rvec") && libis_func_is(f2,"cvec") && FRS(f1)==FCS(f2)){ f=libis_func_cvec(FRS(f1)); libis_cvec_add_cvec_rvec(FCS(f),FCV(f),FCV(f2),FRV(f1)); }
  else if(libis_func_is(f1,"cvec") && libis_func_is(f2,"rvec") && FCS(f1)==FRS(f2)){ f=libis_func_cvec(FCS(f1)); libis_cvec_add_cvec_rvec(FCS(f),FCV(f),FCV(f1),FRV(f2)); }
  else if(libis_func_is(f1,"cvec") && libis_func_is(f2,"cvec") && FCS(f1)==FCS(f2)){ f=libis_func_cvec(FCS(f1)); libis_cvec_add_cvec_cvec  (FCS(f),FCV(f),FCV(f1),FCV(f2)); }
  else { FUNC_ERROR_ARG2("libis_func_vec_add",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

/**
 @if en
 @brief Compute `f1 - f2` for two real or complex vectors of the same size. The result is real only when both inputs are real.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_vec_sub(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rvec(), libis_rvec_sub_rvec_rvec(), libis_func_cvec(), libis_cvec_sub_rvec_cvec()
 @else
 @brief 同じ大きさの実または複素ベクトルについて `f1 - f2` を計算する。両方が実数型のときだけ実数型の結果を返す。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_vec_sub(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rvec(), libis_rvec_sub_rvec_rvec(), libis_func_cvec(), libis_cvec_sub_rvec_cvec()
 @endif
 */
func_t *libis_func_vec_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_is(f1,"rvec") && libis_func_is(f2,"rvec") && FRS(f1)==FRS(f2)){ f=libis_func_rvec(FRS(f1)); libis_rvec_sub_rvec_rvec   (FRS(f),FRV(f),FRV(f1),FRV(f2)); }
  else if(libis_func_is(f1,"rvec") && libis_func_is(f2,"cvec") && FRS(f1)==FCS(f2)){ f=libis_func_cvec(FRS(f1)); libis_cvec_sub_rvec_cvec(FCS(f),FCV(f),FRV(f1),FCV(f2)); }
  else if(libis_func_is(f1,"cvec") && libis_func_is(f2,"rvec") && FCS(f1)==FRS(f2)){ f=libis_func_cvec(FCS(f1)); libis_cvec_sub_cvec_rvec(FCS(f),FCV(f),FCV(f1),FRV(f2)); }
  else if(libis_func_is(f1,"cvec") && libis_func_is(f2,"cvec") && FCS(f1)==FCS(f2)){ f=libis_func_cvec(FCS(f1)); libis_cvec_sub_cvec_cvec   (FCS(f),FCV(f),FCV(f1),FCV(f2)); }
  else { FUNC_ERROR_ARG2("libis_func_vec_sub",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

////////////////////////////////////////////////////////////////////////////////////////////////

#define FRR(f) f->p.rmat->m
#define FCR(f) libis_func_cmat_rows(f)
#define FRC(f) f->p.rmat->n
#define FCC(f) libis_func_cmat_cols(f)
#define FRD(f) f->p.rmat->LD
#define FCD(f) libis_func_cmat_ld(f)
#define FRM(f) f->p.rmat->A
#define FCM(f) libis_func_cmat_p(f)

/**
 @if en
 @brief Compute `f1 + f2` for two real or complex matrices of the same size. The result is real only when both inputs are real.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mat_add(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rmat(), libis_rmat_add_rmat_rmat(), libis_func_cmat(), libis_cmat_add_cmat_rmat()
 @else
 @brief 同じ大きさの実または複素行列について `f1 + f2` を計算する。両方が実数型のときだけ実数型の結果を返す。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mat_add(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rmat(), libis_rmat_add_rmat_rmat(), libis_func_cmat(), libis_cmat_add_cmat_rmat()
 @endif
 */
func_t *libis_func_mat_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_is(f1,"rmat") && libis_func_is(f2,"rmat") && FRR(f1)==FRR(f2) && FRC(f1)==FRC(f2)){ f=libis_func_rmat(FRR(f1),FRC(f1)); libis_rmat_add_rmat_rmat     (FRR(f),FRC(f),FRM(f),FRD(f),FRM(f1),FRD(f1),FRM(f2),FRD(f2)); }
  else if(libis_func_is(f1,"rmat") && libis_func_is(f2,"cmat") && FRR(f1)==FCR(f2) && FRC(f1)==FCC(f2)){ f=libis_func_cmat(FRR(f1),FRC(f1)); libis_cmat_add_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f2),FCD(f2),FRM(f1),FRD(f1)); }
  else if(libis_func_is(f1,"cmat") && libis_func_is(f2,"rmat") && FCR(f1)==FRR(f2) && FCC(f1)==FRC(f2)){ f=libis_func_cmat(FCR(f1),FCC(f1)); libis_cmat_add_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FRM(f2),FRD(f2)); }
  else if(libis_func_is(f1,"cmat") && libis_func_is(f2,"cmat") && FCR(f1)==FCR(f2) && FCC(f1)==FCC(f2)){ f=libis_func_cmat(FCR(f1),FCC(f1)); libis_cmat_add_cmat_cmat     (FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FCM(f2),FCD(f2)); }
  else { FUNC_ERROR_ARG2("libis_func_mat_add",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

/**
 @if en
 @brief Compute `f1 - f2` for two real or complex matrices of the same size. The result is real only when both inputs are real.
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mat_sub(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rmat(), libis_rmat_sub_rmat_rmat(), libis_func_cmat(), libis_cmat_sub_rmat_cmat()
 @else
 @brief 同じ大きさの実または複素行列について `f1 - f2` を計算する。両方が実数型のときだけ実数型の結果を返す。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mat_sub(f1, f2);
 @endcode
 @see libis_func_is(), libis_func_rmat(), libis_rmat_sub_rmat_rmat(), libis_func_cmat(), libis_cmat_sub_rmat_cmat()
 @endif
 */
func_t *libis_func_mat_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL;
  if     (libis_func_is(f1,"rmat") && libis_func_is(f2,"rmat") && FRR(f1)==FRR(f2) && FRC(f1)==FRC(f2)){ f=libis_func_rmat(FRR(f1),FRC(f1)); libis_rmat_sub_rmat_rmat      (FRR(f),FRC(f),FRM(f),FRD(f),FRM(f1),FRD(f1),FRM(f2),FRD(f2)); }
  else if(libis_func_is(f1,"rmat") && libis_func_is(f2,"cmat") && FRR(f1)==FCR(f2) && FRC(f1)==FCC(f2)){ f=libis_func_cmat(FRR(f1),FRC(f1)); libis_cmat_sub_rmat_cmat(FCR(f),FCC(f),FCM(f),FCD(f),FRM(f1),FRD(f1),FCM(f2),FCD(f2)); }
  else if(libis_func_is(f1,"cmat") && libis_func_is(f2,"rmat") && FCR(f1)==FRR(f2) && FCC(f1)==FRC(f2)){ f=libis_func_cmat(FCR(f1),FCC(f1)); libis_cmat_sub_cmat_rmat(FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FRM(f2),FRD(f2)); }
  else if(libis_func_is(f1,"cmat") && libis_func_is(f2,"cmat") && FCR(f1)==FCR(f2) && FCC(f1)==FCC(f2)){ f=libis_func_cmat(FCR(f1),FCC(f1)); libis_cmat_sub_cmat_cmat      (FCR(f),FCC(f),FCM(f),FCD(f),FCM(f1),FCD(f1),FCM(f2),FCD(f2)); }
  else { FUNC_ERROR_ARG2("libis_func_mat_sub",f1,f2); }
  f1=libis_func_del(f1);
  f2=libis_func_del(f2);
  return f;
}

//EOF
