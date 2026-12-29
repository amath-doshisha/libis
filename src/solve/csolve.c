/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_cmulti.h"
#include"is_ivec.h"
#include"is_rmat.h"
#include"is_cmat.h"
#include"is_csolve.h"
#include"is_cvec.h"
#include"is_rvec.h"

/**
 @file  csolve.c
 @brief 多倍長精度実数型cmultiによる線形方程式A*X=Bの解法に関する関数の定義.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

#define MA(I,J) (MAT(A,(I),(J),LDA))
#define MB(I,J) (MAT(B,(I),(J),LDB))
#define MC(I,J) (MAT(C,(I),(J),LDC))

/////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name 線形方程式 A*X=B の解法に関する関数 */
/** @{ */

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_lsolve_cmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_lsolve_cmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_lsolve_cmat_cmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int info,LDC;
  cmulti **C=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,cmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  cmat_copy_cmat(n,n,C,LDC,A,LDA);             // C(n,n)=A(n,n)
  cmat_copy_cmat(n,m,X,LDX,B,LDB);             // X(n,m)=B(n,m)
  csolve_gauss_sweeper(n,m,X,LDX,C,LDC,&info); // solve A*X=B
  C=cmat_free(LDC,n,C);
  return info;
}

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_lsolve_cmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), cmat_copy_rmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_lsolve_cmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), cmat_copy_rmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_lsolve_cmat_rmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC;
  cmulti **C=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,cmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  cmat_copy_cmat(n,n,C,LDC,A,LDA);             // C(n,n)=A(n,n)
  cmat_copy_rmat(n,m,X,LDX,B,LDB);             // X(n,m)=B(n,m)
  csolve_gauss_sweeper(n,m,X,LDX,C,LDC,&info); // solve A*X=B
  C=cmat_free(LDC,n,C);
  return info;
}

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_lsolve_rmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), rmat_get_prec_max(), cmat_copy_rmat(), cmat_copy_cmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_lsolve_rmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), rmat_get_prec_max(), cmat_copy_rmat(), cmat_copy_cmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_lsolve_rmat_cmat(int n, int m, cmulti **X, int LDX, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int info,LDC;
  cmulti **C=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  cmat_copy_rmat(n,n,C,LDC,A,LDA);             // C(n,n)=A(n,n)
  cmat_copy_cmat(n,m,X,LDX,B,LDB);             // X(n,m)=B(n,m)
  csolve_gauss_sweeper(n,m,X,LDX,C,LDC,&info); // solve A*X=B
  C=cmat_free(LDC,n,C);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_rsolve_cmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_transpose_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_rsolve_cmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_transpose_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_rsolve_cmat_cmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **B, int LDB)
{
  int info,LDC,LDY;
  cmulti **C=NULL,**Y=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,cmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  LDY=n; Y=cmat_allocate_prec(LDY,m,cmat_get_prec_max(m,n,X,LDX)); // Y(n,m)
  cmat_transpose_cmat(n,n,C,LDC,A,LDA);        // C(n,n)=A(n,n)'
  cmat_transpose_cmat(m,n,Y,LDY,B,LDB);        // Y(n,m)=B(m,n)'
  csolve_gauss_sweeper(n,m,Y,LDY,C,LDC,&info); // solve A'*Y=B'  <->  X*A=B
  cmat_transpose_cmat(n,m,X,LDX,Y,LDY);        // X(m,n)=Y(n,m)'
  C=cmat_free(LDC,n,C);
  Y=cmat_free(LDY,m,Y);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_rsolve_cmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_transpose_cmat(), cmat_transpose_rmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_rsolve_cmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_transpose_cmat(), cmat_transpose_rmat(), csolve_gauss_sweeper(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_rsolve_cmat_rmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC,LDY;
  cmulti **C=NULL,**Y=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,cmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  LDY=n; Y=cmat_allocate_prec(LDY,m,cmat_get_prec_max(m,n,X,LDX)); // Y(n,m)
  cmat_transpose_cmat(n,n,C,LDC,A,LDA);        // C(n,n)=A(n,n)'
  cmat_transpose_rmat(m,n,Y,LDY,B,LDB);        // Y(n,m)=B(m,n)'
  csolve_gauss_sweeper(n,m,Y,LDY,C,LDC,&info); // solve A'*Y=B'  <->  X*A=B
  cmat_transpose_cmat(n,m,X,LDX,Y,LDY);        // X(m,n)=Y(n,m)'
  C=cmat_free(LDC,n,C);
  Y=cmat_free(LDY,m,Y);
  return info;
}

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Dimension n.
 @param[in] m Dimension m.
 @param[out] X Result storage for X.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @return Zero on success. Check the elimination status before using X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `info`.
 @code{.c}
 int result = cmat_rsolve_rmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), rmat_get_prec_max(), cmat_get_prec_max(), cmat_transpose_rmat(), cmat_transpose_cmat(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 寸法 n。
 @param[in] m 寸法 m。
 @param[out] X 結果 X の格納先。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @return 成功時 0。X を使う前に消去の状態値を確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `info`。
 @code{.c}
 int result = cmat_rsolve_rmat_cmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see cmat_allocate_prec(), rmat_get_prec_max(), cmat_get_prec_max(), cmat_transpose_rmat(), cmat_transpose_cmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int cmat_rsolve_rmat_cmat(int n, int m, cmulti **X, int LDX, rmulti **A, int LDA, cmulti **B, int LDB)
{
  int info,LDC,LDY;
  cmulti **C=NULL,**Y=NULL;
  LDC=n; C=cmat_allocate_prec(LDC,n,rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  LDY=n; Y=cmat_allocate_prec(LDY,m,cmat_get_prec_max(m,n,X,LDX)); // Y(n,m)
  cmat_transpose_rmat(n,n,C,LDC,A,LDA);        // C(n,n)=A(n,n)'
  cmat_transpose_cmat(m,n,Y,LDY,B,LDB);        // Y(n,m)=B(m,n)'
  csolve_gauss_sweeper(n,m,Y,LDY,C,LDC,&info); // solve A'*Y=B'  <->  X*A=B
  cmat_transpose_cmat(n,m,X,LDX,Y,LDY);        // X(m,n)=Y(n,m)'
  C=cmat_free(LDC,n,C);
  Y=cmat_free(LDY,m,Y);
  return info;
}

/**
 @if en
 @brief Solve A X = B and overwrite the right-hand sides.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief A X = B を解いて右辺に上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see cmat_allocate_prec(), cmat_get_prec_max(), cmat_copy_cmat(), csolve_gauss_sweeper(), cmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info)
{
  cmulti **C=NULL;
  C=cmat_allocate_prec(n,n,cmat_get_prec_max(n,NRHS,B,LDB));
  cmat_copy_cmat(n,n,C,n,A,LDA);
  //  csolve_lu(n,NRHS,B,LDB,C,n,info);
  csolve_gauss_sweeper(n,NRHS,B,LDB,C,n,info);
  C=cmat_free(n,n,C);
}

/**
 @if en
 @brief Compute R = B − A X.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[out] R Result storage for R.
 @param[in] LDR Leading dimension in elements.
 @param[in] A Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] LDX Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see cmat_copy_cmat(), cmat_sub_mmul_cmat_cmat(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 残差 R = B − A X を計算。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[out] R 結果 R の格納先。
 @param[in] LDR 格納寸法（要素単位）。
 @param[in] A 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see cmat_copy_cmat(), cmat_sub_mmul_cmat_cmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve_residual(int n, int NRHS, cmulti **R, int LDR, cmulti **A, int LDA, cmulti **X, int LDX, cmulti **B, int LDB)
{
  cmat_copy_cmat(n,NRHS,R,LDR,B,LDB);              // R=B
  cmat_sub_mmul_cmat_cmat(n,n,NRHS,R,LDR,A,LDA,X,LDX);  // R=R-A*X
}

/** @} */

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name LU分解に関する関数 */
/** @{ */

/**
 @if en
 @brief Factor A and solve A X = B by substitution.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see ivec_allocate(), csolve_lu_decomp(), csolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief A を LU 分解して代入により A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see ivec_allocate(), csolve_lu_decomp(), csolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve_lu(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info)
{
  int ret=0,*p=NULL;
  // allocate
  p=ivec_allocate(n);
  // LU decomposition
  csolve_lu_decomp(n,A,LDA,p,&ret);
  // solve by A=L*U,L*y=b,U*x=y
  if(ret==0){ csolve_lu_backsubs(n,NRHS,B,LDB,A,LDA,p); }
  // free
  p=ivec_free(p);
  // done
  (*info)=ret;
}

/**
 @if en
 @brief Store an LU factorization and pivot indices.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[out] p Result storage for p.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rabs_c(), gt_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 分解とピボット添字を格納。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] p 結果 p の格納先。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rabs_c(), gt_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve_lu_decomp(int n, cmulti **A, int LDA, int *p, int *info)
{
  int prec,ret=0,i,j,k,l;
  cmulti *a=NULL;
  rmulti *c=NULL,*value=NULL;
  // allocate
  prec=cmat_get_prec_max(n,n,A,LDA);
  a=callocate_prec(prec);
  c=rallocate_prec(prec);
  value=rallocate_prec(prec);
  // LU分解
  for(k=0; k<n; k++){
    // pivot select
    rabs_c(value,MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      rabs_c(c,MA(j,k));
      if(gt_rr(c,value)) { l=j; rset_r(value,c); } // value=c
    }
    // エラー処理
    if(ris_zero(value)) { ret=l+1; break; }
    p[k]=l;
    // swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	cswap(MA(k,j),MA(l,j));
      }
    }
    // L行列とU行列の作成
    for(i=k+1; i<n; i++){
      cdiv_cc(a,MA(i,k),MA(k,k));
      // L行列 A(i,k)=a
      cset_c(MA(i,k),a);
      // U行列 A(i,k+1:end)+=(-a)*A(k,k+1:end)
      for(j=k+1; j<n; j++){
	csub_mul_cc(MA(i,j),a,MA(k,j));
      }
    }
  }
  // done
  a=cmfree(a);
  c=rmfree(c);
  value=rmfree(value);
  (*info)=ret;
}

/**
 @if en
 @brief Solve in place from LU factors and pivot indices.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[in] p Input p.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cmat_swap_rows(), csub_mul_cc(), cset_d(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 因子とピボット添字を使い右辺を解で上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] p 入力 p。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cmat_swap_rows(), csub_mul_cc(), cset_d(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve_lu_backsubs(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *p)
{
  int prec,i,j,k;
  cmulti *a=NULL,*b=NULL;
  // allocate
  prec=cmat_get_prec_max(n,NRHS,B,LDB);
  a=callocate_prec(prec);
  b=callocate_prec(prec);
  // y=inv(L)*b
  for(k=0; k<n-1; k++){
    // swap b(k)<-> b(p[k])
    cmat_swap_rows(n,NRHS,B,LDB,k,p[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++){
	csub_mul_cc(MB(i,j),MA(i,k),MB(k,j));
      }
    }
  }
  // x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      cset_d(a,0);
      for(i=k+1; i<n; i++){
	cadd_mul_cc(a,MA(k,i),MB(i,j));
      }
      csub_cc(MB(k,j),MB(k,j),a);
      cdiv_cc(b,MB(k,j),MA(k,k));
      cset_c(MB(k,j),b);
    }
  }
  // done
  a=cmfree(a);
  b=cmfree(b);
}

/** @} */

////////////////////////////////////////////////////////////////////////////////////////////////

/** @name ガウスの消去法に関する関数 */
/** @{ */

/**
 @if en
 @brief Eliminate columns of A while transforming B.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rvec_allocate_prec(), cvec_allocate_prec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief B を変換しながら A の列を掃き出す。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), rallocate_prec(), rvec_allocate_prec(), cvec_allocate_prec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void csolve_gauss_sweeper(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info)
{
  int prec,p0,p1,ret=0,i,j,k,l;
  cmulti *a=NULL,*b=NULL;
  rmulti *value=NULL,*c=NULL;
  //ワークスペース  
  int rws_size; rmulti **rws=NULL;  
  int cws_size; cmulti **cws=NULL;
  // allocate
  p0=cmat_get_prec_max(n,NRHS,B,LDB);
  p1=cmat_get_prec_max(n,n,A,LDA);
  prec=MAX2(p0,p1);
  a=callocate_prec(prec);
  b=callocate_prec(prec);
  c=rallocate_prec(prec);
  value=rallocate_prec(prec);
  rws_size=2; rws=rvec_allocate_prec(rws_size,prec);
  cws_size=2; cws=cvec_allocate_prec(cws_size,prec);
  for(k=0; k<n; k++){
    //pivot select
    rabs_c_ws(value,MA(k,k),rws_size,rws);
    for(l=k,j=k+1; j<n; j++){
      rabs_c_ws(c,MA(j,k),rws_size,rws);
      if(gt_rr(c,value)) { l=j; rset_r(value,c); } // value=c
    }
    if(ris_zero(value)) { ret=l+1; break; } // error
    if(l!=k){
      cmat_swap_rows(n,NRHS,B,LDB,k,l);       //swap b(k) <-> b(l)
      if(l!=k) cmat_swap_rows(n,n,A,LDA,k,l); //swap A(k,:) <-> A(l,:)
    }
    //軸要素を1にする
    cinv_c_ws(a,MA(k,k),rws_size,rws,cws_size,cws);
    for(j=k; j<n; j++)    { cmul_cc_ws(MA(k,j),a,MA(k,j),rws_size,rws,cws_size,cws); }
    for(j=0; j<NRHS; j++) { cmul_cc_ws(MB(k,j),a,MB(k,j),rws_size,rws,cws_size,cws); }
    //軸要素以外が 0 になるように他の列から軸要素の列を引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	cset_c(a,MA(i,k));
	for(j=k; j<n; j++){
	  csub_mul_cc_ws(MA(i,j),a,MA(k,j),rws_size,rws,cws_size,cws);
	}
	for(j=0; j<NRHS; j++){
	  csub_mul_cc_ws(MB(i,j),a,MB(k,j),rws_size,rws,cws_size,cws);
	}
      }
    }
  }  
  //後退代入 x=inv(U)*b
  if(ret==0){
    for(k=0; k<NRHS; k++){
      for(i=n-1; i>=0; i--){
	for(j=n-1; j>=i+1; j--){
	  csub_mul_cc_ws(MB(i,k),MA(i,j),MB(j,k),rws_size,rws,cws_size,cws);
	}
      }
    }
  }
  // free
  a=cmfree(a);
  b=cmfree(b);
  c=rmfree(c);
  value=rmfree(value);
  rws=rvec_free(rws_size,rws);
  cws=cvec_free(cws_size,cws);
  // done
  (*info)=ret;
}

/** @} */

//EOF
