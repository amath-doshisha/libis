/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rmat.h"
#include"is_rsolve.h"
#include"is_rvec.h"

/**
 @file  rsolve.c
 @brief 多倍長精度実数型rmultiによる線形方程式A*X=Bの解法に関する関数の定義.
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
 */

#define MA(I,J) (MAT(A,(I),(J),LDA))
#define MB(I,J) (MAT(B,(I),(J),LDB))
#define MC(I,J) (MAT(C,(I),(J),LDC))

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name 線形方程式 A*X=B の解法に関する関数 */
/** @{ */

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
/**
 @if en
 @brief Solve A X = B with square A.
 @param[in] n Order of A.
 @param[in] m Number of columns of B and X.
 @param[out] X X, n by m.
 @param[in] LDX Column stride of X in elements, at least n.
 @param[in] A A, n by n.
 @param[in] LDA Column stride of A in elements, at least n.
 @param[in] B B, n by m.
 @param[in] LDB Column stride of B in elements, at least n.
 @return 0 on success or the one-based index of a zero pivot. Discard X on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rmat_lsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_copy_rmat(), libis_rsolve_gauss_sweeper(), libis_rmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し A X = B を解く。
 @param[in] n 正方行列 A の次数。
 @param[in] m B と X の列数。
 @param[out] X n 行 m 列の X。
 @param[in] LDX X の列間隔（要素数）。n 以上。
 @param[in] A n 行 n 列の A。
 @param[in] LDA A の列間隔（要素数）。n 以上。
 @param[in] B n 行 m 列の B。
 @param[in] LDB B の列間隔（要素数）。n 以上。
 @return 成功時は 0、失敗時はゼロピボットの位置（1 始まり）。失敗時の X は使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_lsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_copy_rmat(), libis_rsolve_gauss_sweeper(), libis_rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_rmat_lsolve_rmat_rmat(int n, int m, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC;
  rmulti **C=NULL;
  LDC=n; C=libis_rmat_allocate_prec(LDC,n,libis_rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  libis_rmat_copy_rmat(n,n,C,LDC,A,LDA); // C(n,n)=A(n,n)
  libis_rmat_copy_rmat(n,m,X,LDX,B,LDB); // X(n,m)=B(n,m)
  libis_rsolve_gauss_sweeper(n,m,X,LDX,C,LDC,&info); // solve A*X=B
  C=libis_rmat_free(LDC,n,C);
  return info;
}


// solve X*A=B where A(n,n), B(m,n) and X(m,n)
/**
 @if en
 @brief Solve X A = B with square A.
 @param[in] n Order of A.
 @param[in] m Number of rows of B and X.
 @param[out] X X, m by n.
 @param[in] LDX Column stride of X in elements, at least m.
 @param[in] A A, n by n.
 @param[in] LDA Column stride of A in elements, at least n.
 @param[in] B B, m by n.
 @param[in] LDB Column stride of B in elements, at least m.
 @return 0 on success or the one-based index of a zero pivot. Discard X on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rmat_rsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_transpose_rmat(), libis_rsolve_gauss_sweeper(), libis_rmat_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 正方行列 A に対し X A = B を解く。
 @param[in] n 正方行列 A の次数。
 @param[in] m B と X の行数。
 @param[out] X m 行 n 列の X。
 @param[in] LDX X の列間隔（要素数）。m 以上。
 @param[in] A n 行 n 列の A。
 @param[in] LDA A の列間隔（要素数）。n 以上。
 @param[in] B m 行 n 列の B。
 @param[in] LDB B の列間隔（要素数）。m 以上。
 @return 成功時は 0、失敗時はゼロピボットの位置（1 始まり）。失敗時の X は使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rmat_rsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see libis_rmat_allocate_prec(), libis_rmat_get_prec_max(), libis_rmat_transpose_rmat(), libis_rsolve_gauss_sweeper(), libis_rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_rmat_rsolve_rmat_rmat(int n, int m, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC,LDY;
  rmulti **C=NULL,**Y=NULL;
  LDC=n; C=libis_rmat_allocate_prec(LDC,n,libis_rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  LDY=n; Y=libis_rmat_allocate_prec(LDY,m,libis_rmat_get_prec_max(m,n,X,LDX)); // Y(n,m)
  libis_rmat_transpose_rmat(n,n,C,LDC,A,LDA);        // C(n,n)=A(n,n)'
  libis_rmat_transpose_rmat(m,n,Y,LDY,B,LDB);        // Y(n,m)=B(m,n)'
  libis_rsolve_gauss_sweeper(n,m,Y,LDY,C,LDC,&info); // solve A'*Y=B'  <->  X*A=B
  libis_rmat_transpose_rmat(n,m,X,LDX,Y,LDY);        // X(m,n)=Y(n,m)'
  C=libis_rmat_free(LDC,n,C);
  Y=libis_rmat_free(LDY,m,Y);
  return info;
}

/**
 @if en
 @brief Solve A X = B by Gaussian elimination with partial pivoting.
 @param[in] n Order of the square matrix.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides, overwritten with X on success.
 @param[in] LDB Column stride of B, at least n.
 @param[in] A Coefficients copied at the maximum precision in B.
 @param[in] LDA Column stride of A, at least n.
 @param[out] info Zero on success. A positive value indicates a one-based zero pivot. Discard partial output on failure.
 @details Use disjoint caller-owned column-major arrays. Scalar operations use destination precision and the current rounding mode. No return value.
 @see Higham, Accuracy and Stability of Numerical Algorithms, and samples/c/solve.c.
 @code{.c}
 libis_rsolve(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @else
 @brief 部分ピボット選択付きガウス消去法で A X = B を解く。
 @param[in] n 正方行列 A の次数。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B 右辺行列。成功時は解 X が格納される。
 @param[in] LDB B の列間隔（要素数）。n 以上。
 @param[in] A 係数行列。B の最大精度で複製するため、元の A は変化しない。
 @param[in] LDA A の列間隔（要素数）。n 以上。
 @param[out] info 成功時は 0。正ならゼロピボットの位置（1 始まり）。失敗時は B の途中結果を使わない。
 @details A と B は呼出側所有の重ならない列優先配列。演算には出力先の精度と現在の丸めモードを使う。戻り値なし。
 @see Higham, Accuracy and Stability of Numerical Algorithms, samples/c/solve.c
 @code{.c}
 libis_rsolve(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @endif
 */
void libis_rsolve(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  rmulti **C=NULL;
  C=libis_rmat_allocate_prec(n,n,libis_rmat_get_prec_max(n,NRHS,B,LDB));
  libis_rmat_copy_rmat(n,n,C,n,A,LDA);
  libis_rsolve_gauss_sweeper(n,NRHS,B,LDB,C,n,info);
  C=libis_rmat_free(n,n,C);
}

/**
 @if en
 @brief Compute R = B − A X.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[out] R Residual matrix with n rows and NRHS columns.
 @param[in] LDR Leading dimension in elements.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] LDX Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_rmat_copy_rmat(), libis_rmat_sub_mmul_rmat_rmat(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 残差 R = B − A X を計算。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[out] R n 行 NRHS 列の残差行列の格納先。
 @param[in] LDR 格納寸法（要素単位）。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_rmat_copy_rmat(), libis_rmat_sub_mmul_rmat_rmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rsolve_residual(int n, int NRHS, rmulti **R, int LDR, rmulti **A, int LDA, rmulti **X, int LDX, rmulti **B, int LDB)
{
  libis_rmat_copy_rmat(n,NRHS,R,LDR,B,LDB);              // R=B
  libis_rmat_sub_mmul_rmat_rmat(n,n,NRHS,R,LDR,A,LDA,X,LDX);  // R=R-A*X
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
 @param[in,out] A Square coefficient matrix of order n, overwritten during elimination.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Zero on success or the one-based index of a zero pivot on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see libis_ivec_allocate(), libis_rsolve_lu_decomp(), libis_rsolve_lu_backsubs(), libis_ivec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief A を LU 分解して代入により A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 消去の過程で上書きされる n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 成功時は 0、失敗時はゼロピボットの位置（1 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see libis_ivec_allocate(), libis_rsolve_lu_decomp(), libis_rsolve_lu_backsubs(), libis_ivec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rsolve_lu(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  int ret=0,*p=NULL;
  // allocate
  p=libis_ivec_allocate(n);
  // LU decomposition
  libis_rsolve_lu_decomp(n,A,LDA,p,&ret);
  // solve by A=L*U,L*y=b,U*x=y
  if(ret==0){ libis_rsolve_lu_backsubs(n,NRHS,B,LDB,A,LDA,p); }
  // free
  p=libis_ivec_free(p);
  // done
  (*info)=ret;
}


/**
 @if en
 @brief Store an LU factorization and pivot indices.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[out] p Zero-based pivot row indices for A.
 @param[out] info Zero on success or the one-based index of a zero pivot on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 分解とピボット添字を格納。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] p ピボット行の添字列（0 始まり）。
 @param[out] info 成功時は 0、失敗時はゼロピボットの位置（1 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rsolve_lu_decomp(int n, rmulti **A, int LDA, int *p, int *info)
{
  int prec,ret=0,i,j,k,l;
  rmulti *a=NULL,*value=NULL;
  //allocate
  prec=libis_rmat_get_prec_max(n,n,A,LDA);
  a=libis_rallocate_prec(prec);
  value=libis_rallocate_prec(prec);
  // LU分解
  for(k=0; k<n; k++){    
    // pivot select
    libis_rabs_r(value,MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      libis_rabs_r(a,MA(j,k));
      if(libis_gt_rr(a,value)) { l=j; libis_rset_r(value,a); } // value=a
    }
    // エラー処理
    if(libis_ris_zero(value)) { ret=l+1; break; }
    p[k]=l;
    // swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	libis_rswap(MA(k,j),MA(l,j));
      }
    }
    // L行列とU行列の作成
    for(i=k+1; i<n; i++){
      libis_rdiv_rr(a,MA(i,k),MA(k,k));
      // L行列 A(i,k)=a
      libis_rset_r(MA(i,k),a);
      // U行列 A(i,k+1:end)+=(-a)*A(k,k+1:end)
      for(j=k+1; j<n; j++){
	libis_rsub_mul_rr(MA(i,j),a,MA(k,j));
      }
    }
  }
  // done
  a=libis_rmfree(a);
  value=libis_rmfree(value);
  (*info)=ret;
}

/**
 @if en
 @brief Solve in place from LU factors and pivot indices.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in] A LU factors stored by the decomposition routine, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[in] p Zero-based pivot row indices for A.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rmat_swap_rows(), libis_rsub_mul_rr(), libis_rset_d(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 因子とピボット添字を使い右辺を解で上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A LU 分解で得た n 行 n 列の配列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] p ピボット行の添字列（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rmat_swap_rows(), libis_rsub_mul_rr(), libis_rset_d(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rsolve_lu_backsubs(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *p)
{
  int prec,i,j,k;
  rmulti *a=NULL,*b=NULL;
  // allocate
  prec=libis_rmat_get_prec_max(n,NRHS,B,LDB);
  a=libis_rallocate_prec(prec);
  b=libis_rallocate_prec(prec);
  // y=inv(L)*b
  for(k=0; k<n-1; k++){
    // swap b(k)<-> b(p[k])
    libis_rmat_swap_rows(n,NRHS,B,LDB,k,p[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++){
	libis_rsub_mul_rr(MB(i,j),MA(i,k),MB(k,j));
      }
    }
  }
  // x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      libis_rset_d(a,0);
      for(i=k+1; i<n; i++){
	libis_radd_mul_rr(a,MA(k,i),MB(i,j));
      }
      libis_rsub_rr(MB(k,j),MB(k,j),a);
      libis_rdiv_rr(b,MB(k,j),MA(k,k));
      libis_rset_r(MB(k,j),b);
    }
  }
  // done
  a=libis_rmfree(a);
  b=libis_rmfree(b);
}

/** @} */

//////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name ガウスの消去法に関する関数 */
/** @{ */

/**
 @if en
 @brief Normalize the pivot row, subtract multiples of it from subsequent rows and perform back substitution.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Square coefficient matrix of order n, overwritten during elimination.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Zero on success or the one-based index of a zero pivot on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rabs_r(), libis_gt_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ピボット行を正規化し、その倍を下の各行から引いて消去した後、後退代入する。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 消去の過程で上書きされる n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] info 成功時は 0、失敗時はゼロピボットの位置（1 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rabs_r(), libis_gt_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rsolve_gauss_sweeper(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  int p0,p1,prec,ret=0,i,j,k,l;
  rmulti *a=NULL,*value=NULL;
  rmulti **rws=NULL;
  int rws_size; //ワークスペース
  // allocate
  p0=libis_rmat_get_prec_max(n,NRHS,B,LDB);
  p1=libis_rmat_get_prec_max(n,n,A,LDA);
  prec=MAX2(p0,p1);
  a=libis_rallocate_prec(prec);
  value=libis_rallocate_prec(prec);
  rws_size=1; rws=libis_rvec_allocate_prec(rws_size,prec);
  // 上三角化
  for(k=0; k<n; k++){
    // ピボット選択
    libis_rabs_r(value,MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      libis_rabs_r(a,MA(j,k));
      if(libis_gt_rr(a,value)) { l=j; libis_rset_r(value,a); } // value=a
    }
    if(libis_ris_zero(value)) { ret=l+1; break; } // error
    if(l!=k){
      libis_rmat_swap_rows(n,NRHS,B,LDB,k,l);          //swap b(k) <-> b(l)
      if(l!=k){ libis_rmat_swap_rows(n,n,A,LDA,k,l); } //swap A(k,:) <-> A(l,:)
    }
    //軸要素を1にする
    libis_rinv_r(a,MA(k,k));
    for(j=k; j<n; j++)    { libis_rmul_rr(MA(k,j),a,MA(k,j)); }
    for(j=0; j<NRHS; j++) { libis_rmul_rr(MB(k,j),a,MB(k,j)); }
    // ピボット行の倍を下の各行から引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	libis_rset_r(a,MA(i,k));
	for(j=k; j<n; j++){
	  libis_rsub_mul_rr_ws(MA(i,j),a,MA(k,j),rws_size,rws);
	}
	for(j=0; j<NRHS; j++){
	  libis_rsub_mul_rr_ws(MB(i,j),a,MB(k,j),rws_size,rws);
	}
      }
    }
  }  
  //後退代入 x=inv(U)*b
  if(ret==0){
    for(k=0; k<NRHS; k++){
      for(i=n-1; i>=0; i--){
	for(j=n-1; j>=i+1; j--){
	  libis_rsub_mul_rr_ws(MB(i,k),MA(i,j),MB(j,k),rws_size,rws);
	}
      }
    }
  }
  // free
  a=libis_rmfree(a);
  value=libis_rmfree(value);
  rws=libis_rvec_free(rws_size,rws);
  // done
  (*info)=ret;
}

/** @} */

//EOF
