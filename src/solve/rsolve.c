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
 int result = rmat_lsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_copy_rmat(), rsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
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
 int result = rmat_lsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_copy_rmat(), rsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int rmat_lsolve_rmat_rmat(int n, int m, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC;
  rmulti **C=NULL;
  LDC=n; C=rmat_allocate_prec(LDC,n,rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  rmat_copy_rmat(n,n,C,LDC,A,LDA); // C(n,n)=A(n,n)
  rmat_copy_rmat(n,m,X,LDX,B,LDB); // X(n,m)=B(n,m)
  rsolve_gauss_sweeper(n,m,X,LDX,C,LDC,&info); // solve A*X=B
  C=rmat_free(LDC,n,C);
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
 int result = rmat_rsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_transpose_rmat(), rsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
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
 int result = rmat_rsolve_rmat_rmat(n, m, X, LDX, A, LDA, B, LDB);
 @endcode
 @see rmat_allocate_prec(), rmat_get_prec_max(), rmat_transpose_rmat(), rsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int rmat_rsolve_rmat_rmat(int n, int m, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **B, int LDB)
{
  int info,LDC,LDY;
  rmulti **C=NULL,**Y=NULL;
  LDC=n; C=rmat_allocate_prec(LDC,n,rmat_get_prec_max(n,n,A,LDA)); // C(n,n)
  LDY=n; Y=rmat_allocate_prec(LDY,m,rmat_get_prec_max(m,n,X,LDX)); // Y(n,m)
  rmat_transpose_rmat(n,n,C,LDC,A,LDA);        // C(n,n)=A(n,n)'
  rmat_transpose_rmat(m,n,Y,LDY,B,LDB);        // Y(n,m)=B(m,n)'
  rsolve_gauss_sweeper(n,m,Y,LDY,C,LDC,&info); // solve A'*Y=B'  <->  X*A=B
  rmat_transpose_rmat(n,m,X,LDX,Y,LDY);        // X(m,n)=Y(n,m)'
  C=rmat_free(LDC,n,C);
  Y=rmat_free(LDY,m,Y);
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
 Use disjoint caller-owned column-major arrays. Scalar operations use destination precision and the current rounding mode. No return value.
 @see Higham, Accuracy and Stability of Numerical Algorithms, and samples/c/solve.c.
 @else
 @brief 線形方程式A*X=Bの解法.
 @param[in,out]  B  [in]サイズ(n,NRHS)の行列B.[out]サイズ(n,NRHS)の解の行列X.
 @param[in]      A  サイズnの正方行列で係数行列A.
 @param n 行列の次数。
 @param NRHS 右辺の列数。
 @param LDB B の列間隔（要素数）。
 @param LDA A の列間隔（要素数）。
 @param info 計算の終了状態。正常終了は0。
 部分ピボット選択を使う。info が正ならゼロピボット位置（1始まり）であり、途中結果を破棄する。
 A と B は呼出側所有の重ならない列優先配列。両列間隔は n 以上。B の最大精度で A を複製し、演算結果は出力先の精度と現在の丸めモードに従う。戻り値なし。
 Higham の数値安定性の教科書と samples/c/solve.c 参照。
 @endif
 */
void rsolve(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  rmulti **C=NULL;
  C=rmat_allocate_prec(n,n,rmat_get_prec_max(n,NRHS,B,LDB));
  rmat_copy_rmat(n,n,C,n,A,LDA);
  //e+=rsolve_lu(n,NRHS,B,LDB,C,n,info);
  rsolve_gauss_sweeper(n,NRHS,B,LDB,C,n,info);
  C=rmat_free(n,n,C);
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
 rsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see rmat_copy_rmat(), rmat_sub_mmul_rmat_rmat(), Golub and Van Loan, Matrix Computations.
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
 rsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see rmat_copy_rmat(), rmat_sub_mmul_rmat_rmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rsolve_residual(int n, int NRHS, rmulti **R, int LDR, rmulti **A, int LDA, rmulti **X, int LDX, rmulti **B, int LDB)
{
  rmat_copy_rmat(n,NRHS,R,LDR,B,LDB);              // R=B
  rmat_sub_mmul_rmat_rmat(n,n,NRHS,R,LDR,A,LDA,X,LDX);  // R=R-A*X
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
 rsolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see ivec_allocate(), rsolve_lu_decomp(), rsolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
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
 rsolve_lu(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see ivec_allocate(), rsolve_lu_decomp(), rsolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rsolve_lu(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  int ret=0,*p=NULL;
  // allocate
  p=ivec_allocate(n);
  // LU decomposition
  rsolve_lu_decomp(n,A,LDA,p,&ret);
  // solve by A=L*U,L*y=b,U*x=y
  if(ret==0){ rsolve_lu_backsubs(n,NRHS,B,LDB,A,LDA,p); }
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
 rsolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rabs_r(), gt_rr(), rset_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 分解とピボット添字を格納。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] p 結果 p の格納先。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsolve_lu_decomp(n, A, LDA, p, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rabs_r(), gt_rr(), rset_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rsolve_lu_decomp(int n, rmulti **A, int LDA, int *p, int *info)
{
  int prec,ret=0,i,j,k,l;
  rmulti *a=NULL,*value=NULL;
  //allocate
  prec=rmat_get_prec_max(n,n,A,LDA);
  a=rallocate_prec(prec);
  value=rallocate_prec(prec);
  // LU分解
  for(k=0; k<n; k++){    
    // pivot select
    rabs_r(value,MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      rabs_r(a,MA(j,k));
      if(gt_rr(a,value)) { l=j; rset_r(value,a); } // value=a
    }
    // エラー処理
    if(ris_zero(value)) { ret=l+1; break; }
    p[k]=l;
    // swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	rswap(MA(k,j),MA(l,j));
      }
    }
    // L行列とU行列の作成
    for(i=k+1; i<n; i++){
      rdiv_rr(a,MA(i,k),MA(k,k));
      // L行列 A(i,k)=a
      rset_r(MA(i,k),a);
      // U行列 A(i,k+1:end)+=(-a)*A(k,k+1:end)
      for(j=k+1; j<n; j++){
	rsub_mul_rr(MA(i,j),a,MA(k,j));
      }
    }
  }
  // done
  a=rmfree(a);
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
 rsolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rmat_rows_swap(), rsub_mul_rr(), rset_d(), Golub and Van Loan, Matrix Computations.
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
 rsolve_lu_backsubs(n, NRHS, B, LDB, A, LDA, p);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rmat_rows_swap(), rsub_mul_rr(), rset_d(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rsolve_lu_backsubs(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *p)
{
  int prec,i,j,k;
  rmulti *a=NULL,*b=NULL;
  // allocate
  prec=rmat_get_prec_max(n,NRHS,B,LDB);
  a=rallocate_prec(prec);
  b=rallocate_prec(prec);
  // y=inv(L)*b
  for(k=0; k<n-1; k++){
    // swap b(k)<-> b(p[k])
    rmat_rows_swap(n,NRHS,B,LDB,k,p[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++){
	rsub_mul_rr(MB(i,j),MA(i,k),MB(k,j));
      }
    }
  }
  // x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      rset_d(a,0);
      for(i=k+1; i<n; i++){
	radd_mul_rr(a,MA(k,i),MB(i,j));
      }
      rsub_rr(MB(k,j),MB(k,j),a);
      rdiv_rr(b,MB(k,j),MA(k,k));
      rset_r(MB(k,j),b);
    }
  }
  // done
  a=rmfree(a);
  b=rmfree(b);
}

/** @} */

//////////////////////////////////////////////////////////////////////////////////////////////////////////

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
 rsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rabs_r(), gt_rr(), Golub and Van Loan, Matrix Computations.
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
 rsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rabs_r(), gt_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rsolve_gauss_sweeper(int n, int NRHS, rmulti **B, int LDB, rmulti **A, int LDA, int *info)
{
  int p0,p1,prec,ret=0,i,j,k,l;
  rmulti *a=NULL,*value=NULL;
  rmulti **rws=NULL;
  int rws_size; //ワークスペース
  // allocate
  p0=rmat_get_prec_max(n,NRHS,B,LDB);
  p1=rmat_get_prec_max(n,n,A,LDA);
  prec=MAX2(p0,p1);
  a=rallocate_prec(prec);
  value=rallocate_prec(prec);
  rws_size=1; rws=rvec_allocate_prec(rws_size,prec);
  // 上三角化
  for(k=0; k<n; k++){
    // ピボット選択
    rabs_r(value,MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      rabs_r(a,MA(j,k));
      if(gt_rr(a,value)) { l=j; rset_r(value,a); } // value=a
    }
    if(ris_zero(value)) { ret=l+1; break; } // error
    if(l!=k){
      rmat_rows_swap(n,NRHS,B,LDB,k,l);          //swap b(k) <-> b(l)
      if(l!=k){ rmat_rows_swap(n,n,A,LDA,k,l); } //swap A(k,:) <-> A(l,:)
    }
    //軸要素を1にする
    rinv_r(a,MA(k,k));
    for(j=k; j<n; j++)    { rmul_rr(MA(k,j),a,MA(k,j)); }
    for(j=0; j<NRHS; j++) { rmul_rr(MB(k,j),a,MB(k,j)); }
    //軸要素以外が 0 になるように他の列から軸要素の列を引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	rset_r(a,MA(i,k));
	for(j=k; j<n; j++){
	  rsub_mul_rr_ws(MA(i,j),a,MA(k,j),rws_size,rws);
	}
	for(j=0; j<NRHS; j++){
	  rsub_mul_rr_ws(MB(i,j),a,MB(k,j),rws_size,rws);	 
	}
      }
    }
  }  
  //後退代入 x=inv(U)*b
  if(ret==0){
    for(k=0; k<NRHS; k++){
      for(i=n-1; i>=0; i--){
	for(j=n-1; j>=i+1; j--){
	  rsub_mul_rr_ws(MB(i,k),MA(i,j),MB(j,k),rws_size,rws);
	}
      }
    }
  }
  // free
  a=rmfree(a);
  value=rmfree(value);
  rws=rvec_free(rws_size,rws);
  // done
  (*info)=ret;
}

/** @} */

//EOF
