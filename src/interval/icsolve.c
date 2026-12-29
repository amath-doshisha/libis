/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_rmat.h"
#include"is_cmat.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_ivec.h"
#include"is_irvec.h"
#include"is_icvec.h"
#include"is_irmat.h"
#include"is_icmat.h"
#include"is_icsolve.h"
/**
 @file  icsolve.c
 @brief 多倍長精度実数型cmultiの機械区間演算による線形方程式A*X=Bの解法に関する関数の定義.
 @details icmulti型の関数に関する定義は @ref icmulti.c を参照のこと.
          icmulti型のベクトルの関数に関する定義は @ref icvec.c を参照のこと.
          icmulti型の行列の関数に関する定義は @ref icmat.c を参照のこと.
 */

#define MA0(I,J) (MAT(A0,(I),(J),LDA))
#define MA1(I,J) (MAT(A1,(I),(J),LDA))
#define MB0(I,J) (MAT(B0,(I),(J),LDB))
#define MB1(I,J) (MAT(B1,(I),(J),LDB))
#define MC0(I,J) (MAT(C0,(I),(J),LDC))
#define MC1(I,J) (MAT(C1,(I),(J),LDC))

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name 線形方程式 A*X=B の解法に関する関数 */
/** @{ */

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_lsolve_icmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_lsolve_icmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_lsolve_icmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB)
{
  int p0,p1,info,LDC;
  cmulti **C0=NULL,**C1=NULL;
  p0=cmat_get_prec_max(n,n,A0,LDA); p1=cmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  icmat_copy_icmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);      // C(n,n)=A(n,n)
  icmat_copy_icmat(n,m,X0,LDX,X1,LDX,B0,LDB,B1,LDB);      // X(n,m)=B(n,m)
  icsolve_gauss_sweeper(n,m,X0,X1,LDX,C0,C1,LDC,&info);   // solve A*X=B
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  return info;
}

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_lsolve_icmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icmat_copy_irmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_lsolve_icmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icmat_copy_irmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_lsolve_icmat_irmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB)
{
  int p0,p1,info,LDC;
  cmulti **C0=NULL,**C1=NULL;
  p0=cmat_get_prec_max(n,n,A0,LDA); p1=cmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  icmat_copy_icmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);      // C(n,n)=A(n,n)
  icmat_copy_irmat(n,m,X0,LDX,X1,LDX,B0,LDB,B1,LDB);      // X(n,m)=B(n,m)
  icsolve_gauss_sweeper(n,m,X0,X1,LDX,C0,C1,LDC,&info);   // solve A*X=B
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  return info;
}

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_lsolve_irmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_irmat(), icmat_copy_icmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_lsolve_irmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_irmat(), icmat_copy_icmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_lsolve_irmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB)
{
  int p0,p1,info,LDC;
  cmulti **C0=NULL,**C1=NULL;
  p0=rmat_get_prec_max(n,n,A0,LDA); p1=rmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  icmat_copy_irmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);      // C(n,n)=A(n,n)
  icmat_copy_icmat(n,m,X0,LDX,X1,LDX,B0,LDB,B1,LDB);      // X(n,m)=B(n,m)
  icsolve_gauss_sweeper(n,m,X0,X1,LDX,C0,C1,LDC,&info);   // solve A*X=B
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_rsolve_icmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_transpose_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_rsolve_icmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_transpose_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_rsolve_icmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB)
{
  int p0,p1,info,LDC,LDY;
  cmulti **C0=NULL,**C1=NULL,**Y0=NULL,**Y1=NULL;
  p0=cmat_get_prec_max(n,n,A0,LDA); p1=cmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  p0=cmat_get_prec_max(m,n,X0,LDX); p1=cmat_get_prec_max(m,n,X1,LDX);
  LDY=n; Y0=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); Y1=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); // Y(n,m)
  icmat_transpose_icmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);        // C(n,n)=A(n,n)'
  icmat_transpose_icmat(m,n,Y0,LDY,Y1,LDY,B0,LDB,B1,LDB);        // Y(n,m)=B(m,n)'
  icsolve_gauss_sweeper(n,m,Y0,Y1,LDY,C0,C1,LDC,&info);          // solve A'*Y=B'  <->  X*A=B
  icmat_transpose_icmat(n,m,X0,LDX,X1,LDX,Y0,LDY,Y1,LDY);        // X(m,n)=Y(n,m)'
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  Y0=cmat_free(LDY,m,Y0);
  Y1=cmat_free(LDY,m,Y1);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_rsolve_icmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_transpose_icmat(), icmat_transpose_irmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_rsolve_icmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_transpose_icmat(), icmat_transpose_irmat(), icsolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_rsolve_icmat_irmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB)
{
  int p0,p1,info,LDC,LDY;
  cmulti **C0=NULL,**C1=NULL,**Y0=NULL,**Y1=NULL;
  p0=cmat_get_prec_max(n,n,A0,LDA); p1=cmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  p0=cmat_get_prec_max(m,n,X0,LDX); p1=cmat_get_prec_max(m,n,X1,LDX);
  LDY=n; Y0=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); Y1=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); // Y(n,m)
  icmat_transpose_icmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);        // C(n,n)=A(n,n)'
  icmat_transpose_irmat(m,n,Y0,LDY,Y1,LDY,B0,LDB,B1,LDB);        // Y(n,m)=B(m,n)'
  icsolve_gauss_sweeper(n,m,Y0,Y1,LDY,C0,C1,LDC,&info);          // solve A'*Y=B'  <->  X*A=B
  icmat_transpose_icmat(n,m,X0,LDX,X1,LDX,Y0,LDY,Y1,LDY);        // X(m,n)=Y(n,m)'
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  Y0=cmat_free(LDY,m,Y0);
  Y1=cmat_free(LDY,m,Y1);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X0 Lower result bounds.
 @param[out] X1 Upper result bounds.
 @param[in] LDX Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA Leading dimension in elements.
 @param[in] B0 Lower bounds.
 @param[in] B1 Upper bounds.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = icmat_rsolve_irmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), cmat_allocate_prec(), cmat_get_prec_max(), icmat_transpose_irmat(), icmat_transpose_icmat(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X0 結果の下端。
 @param[out] X1 結果の上端。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B0 下端。
 @param[in] B1 上端。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = icmat_rsolve_irmat_icmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), cmat_allocate_prec(), cmat_get_prec_max(), icmat_transpose_irmat(), icmat_transpose_icmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int icmat_rsolve_irmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB)
{
  int p0,p1,info,LDC,LDY;
  cmulti **C0=NULL,**C1=NULL,**Y0=NULL,**Y1=NULL;
  p0=rmat_get_prec_max(n,n,A0,LDA); p1=rmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=cmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  p0=cmat_get_prec_max(m,n,X0,LDX); p1=cmat_get_prec_max(m,n,X1,LDX);
  LDY=n; Y0=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); Y1=cmat_allocate_prec(LDY,m,MAX2(p0,p1)); // Y(n,m)
  icmat_transpose_irmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);        // C(n,n)=A(n,n)'
  icmat_transpose_icmat(m,n,Y0,LDY,Y1,LDY,B0,LDB,B1,LDB);        // Y(n,m)=B(m,n)'
  icsolve_gauss_sweeper(n,m,Y0,Y1,LDY,C0,C1,LDC,&info);          // solve A'*Y=B'  <->  X*A=B
  icmat_transpose_icmat(n,m,X0,LDX,X1,LDX,Y0,LDY,Y1,LDY);        // X(m,n)=Y(n,m)'
  C0=cmat_free(LDC,n,C0);
  C1=cmat_free(LDC,n,C1);
  Y0=cmat_free(LDY,m,Y0);
  Y1=cmat_free(LDY,m,Y1);
  return info;
}



/**
 @if en
 @brief Solve A X = B and overwrite the right-hand sides.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B0 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in,out] B1 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in] A0 Coefficient storage, n by n.
 @param[in] A1 Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icsolve(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief A X = B を解いて右辺に上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B0 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in,out] B1 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A0 係数行列の領域（n 行 n 列）。
 @param[in] A1 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icsolve(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see cmat_get_prec_max(), cmat_allocate_prec(), icmat_copy_icmat(), icsolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void icsolve(int n, int NRHS, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA, int *info)
{
  int prec0,prec1,prec;
  cmulti **C0=NULL,**C1=NULL;
  prec0=cmat_get_prec_max(n,NRHS,B0,LDB);
  prec1=cmat_get_prec_max(n,NRHS,B1,LDB);
  prec=MAX2(prec0,prec1);
  C0=cmat_allocate_prec(n,n,prec);
  C1=cmat_allocate_prec(n,n,prec);
  icmat_copy_icmat(n,n,C0,n,C1,n,A0,LDA,A1,LDA);
  //e+=icsolve_lu(n,NRHS,B0,B1,LDB,C0,C1,n,info);
  icsolve_gauss_sweeper(n,NRHS,B0,B1,LDB,C0,C1,n,info); 
  C0=cmat_free(n,n,C0);
  C1=cmat_free(n,n,C1);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @} */
/** @name ガウスの消去法に関する関数 */
/** @{ */
   
/**
 @if en
 @brief Eliminate columns of A while transforming B.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B0 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in,out] B1 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A0 Coefficient storage, n by n.
 @param[in,out] A1 Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icsolve_gauss_sweeper(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rvec_allocate_prec(), cvec_allocate_prec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief B を変換しながら A の列を掃き出す。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B0 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in,out] B1 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A0 係数行列の領域（n 行 n 列）。
 @param[in,out] A1 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icsolve_gauss_sweeper(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rvec_allocate_prec(), cvec_allocate_prec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void icsolve_gauss_sweeper(int n, int NRHS, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA, int *info)
{
  int p0,p1,p2,p3,prec,ret=0,i,j,k,l,rws_size,cws_size;
  cmulti *c0=NULL,*c1=NULL,**cws=NULL;
  rmulti *a0=NULL,*a1=NULL,*value0=NULL,*value1=NULL,**rws=NULL;
  // allocate
  p0=cmat_get_prec_max(n,NRHS,B0,LDB);
  p1=cmat_get_prec_max(n,NRHS,B1,LDB);
  p2=cmat_get_prec_max(n,n,A0,LDA);
  p3=cmat_get_prec_max(n,n,A1,LDA);
  p0=MAX2(p0,p1);p2=MAX2(p2,p3);
  prec=MAX2(p0,p2);
  c0=callocate_prec(prec); c1=callocate_prec(prec);
  a0=rallocate_prec(prec); a1=rallocate_prec(prec);
  value0=rallocate_prec(prec); value1=rallocate_prec(prec);
  rws_size=8; rws=rvec_allocate_prec(rws_size,prec);
  cws_size=4; cws=cvec_allocate_prec(cws_size,prec);
  // 上三角化
  for(k=0; k<n; k++){
    // ピボット選択
    irabs_c_ws(value0,value1,MA0(k,k),MA1(k,k),cws_size,cws);
    for(l=k,j=k+1; j<n; j++){
      irabs_c_ws(a0,a1,MA0(j,k),MA1(j,k),cws_size,cws);
      if(gt_rr(a0,value0)) { l=j; irset_r(value0,value1,a0,a1); } // value=a
    }
    if(ris_zero(value0)) { ret=l+1; break; } // error
    if(l!=k){
      cmat_swap_rows(n,NRHS,B0,LDB,k,l);     // swap b0(k) <-> b0(l)
      cmat_swap_rows(n,NRHS,B1,LDB,k,l);     // swap b1(k) <-> b1(l)
      cmat_swap_rows(n,n,A0,LDA,k,l);   
      cmat_swap_rows(n,n,A1,LDA,k,l);        // swap A(k,:) <-> A(l,:)
    }
    // 軸要素を1にする
    icinv_c(c0,c1,MA0(k,k),MA1(k,k));
    for(j=k; j<n; j++) {
      icmul_cc_ws(MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),c0,c1,MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),rws_size,rws,cws_size,cws);
    }
    for(j=0; j<NRHS; j++) {
      icmul_cc_ws(MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),c0,c1,MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),rws_size,rws,cws_size,cws);
    }
    // 軸要素以外が 0 になるように他の列から軸要素の列を引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	icset_c(c0,c1,MA0(i,k),MA1(i,k));
	for(j=k; j<n; j++){
	  icsub_mul_cc_ws(MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),c0,c1,MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),rws_size,rws,cws_size,cws);
        }	
	for(j=0; j<NRHS; j++){
	  icsub_mul_cc_ws(MAT(B0,i,j,LDB),MAT(B1,i,j,LDB),c0,c1,MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),rws_size,rws,cws_size,cws);
	}
      }
    }
  }  
  // 後退代入 x=inv(U)*b
  if(ret==0){
    for(k=0; k<NRHS; k++){
      for(i=n-1; i>=0; i--){
	for(j=n-1; j>=i+1; j--){
	  icsub_mul_cc_ws(MAT(B0,i,k,LDB),MAT(B1,i,k,LDB),MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),MAT(B0,j,k,LDB),MAT(B1,j,k,LDB),rws_size,rws,cws_size,cws);
	}
      }
    }
  }
  // free
  c0=cmfree(c0); c1=cmfree(c1);
  a0=rmfree(a0); a1=rmfree(a1);
  value0=rmfree(value0); value1=rmfree(value1);
  rws=rvec_free(rws_size,rws);
  cws=cvec_free(cws_size,cws);
  // done
  (*info)=ret;
}

/** @} */

//EOF
