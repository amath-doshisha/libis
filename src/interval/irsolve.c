/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_irmulti.h"
#include"is_irvec.h"
#include"is_rmat.h"
#include"is_irmat.h"
#include"is_irsolve.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rvec.h"

/**
 @file  irsolve.c
 @brief 多倍長精度実数型rmultiの機械区間演算による線形方程式A*X=Bの解法に関する関数の定義.
 @details irmulti型の関数に関する定義は @ref irmulti.c を参照のこと.
          irmulti型のベクトルの関数に関する定義は @ref irvec.c を参照のこと.
          irmulti型の行列の関数に関する定義は @ref irmat.c を参照のこと.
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
 int result = irmat_lsolve_irmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_copy_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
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
 int result = irmat_lsolve_irmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_copy_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int irmat_lsolve_irmat_irmat(int n, int m, rmulti **X0, rmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB)
{
  int p0,p1,info,LDC;
  rmulti **C0=NULL,**C1=NULL;
  p0=rmat_get_prec_max(n,n,A0,LDA); p1=rmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=rmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=rmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  irmat_copy_irmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);      // C(n,n)=A(n,n)
  irmat_copy_irmat(n,m,X0,LDX,X1,LDX,B0,LDB,B1,LDB);      // X(n,m)=B(n,m)
  irsolve_gauss_sweeper(n,m,X0,X1,LDX,C0,C1,LDC,&info);   // solve A*X=B
  C0=rmat_free(LDC,n,C0);
  C1=rmat_free(LDC,n,C1);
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
 int result = irmat_rsolve_irmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_transpose_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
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
 int result = irmat_rsolve_irmat_irmat(n, m, X0, X1, LDX, A0, A1, LDA, B0, B1, LDB);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_transpose_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int irmat_rsolve_irmat_irmat(int n, int m, rmulti **X0, rmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB)
{
  int p0,p1,info,LDC,LDY;
  rmulti **C0=NULL,**C1=NULL,**Y0=NULL,**Y1=NULL;
  p0=rmat_get_prec_max(n,n,A0,LDA); p1=rmat_get_prec_max(n,n,A1,LDA);
  LDC=n; C0=rmat_allocate_prec(LDC,n,MAX2(p0,p1)); C1=rmat_allocate_prec(LDC,n,MAX2(p0,p1)); // C(n,n)
  p0=rmat_get_prec_max(m,n,X0,LDX); p1=rmat_get_prec_max(m,n,X1,LDX);
  LDY=n; Y0=rmat_allocate_prec(LDY,m,MAX2(p0,p1)); Y1=rmat_allocate_prec(LDY,m,MAX2(p0,p1)); // Y(n,m)
  irmat_transpose_irmat(n,n,C0,LDC,C1,LDC,A0,LDA,A1,LDA);        // C(n,n)=A(n,n)'
  irmat_transpose_irmat(m,n,Y0,LDY,Y1,LDY,B0,LDB,B1,LDB);        // Y(n,m)=B(m,n)'
  irsolve_gauss_sweeper(n,m,Y0,Y1,LDY,C0,C1,LDC,&info);          // solve A'*Y=B'  <->  X*A=B
  irmat_transpose_irmat(n,m,X0,LDX,X1,LDX,Y0,LDY,Y1,LDY);        // X(m,n)=Y(n,m)'
  C0=rmat_free(LDC,n,C0);
  C1=rmat_free(LDC,n,C1);
  Y0=rmat_free(LDY,m,Y0);
  Y1=rmat_free(LDY,m,Y1);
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
 irsolve(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_copy_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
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
 irsolve(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rmat_allocate_prec(), irmat_copy_irmat(), irsolve_gauss_sweeper(), rmat_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void irsolve(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info)
{
  int prec0,prec1,prec;
  rmulti **C0=NULL, **C1=NULL;
  prec0=rmat_get_prec_max(n,NRHS,B0,LDB);
  prec1=rmat_get_prec_max(n,NRHS,B1,LDB);
  prec=MAX2(prec0,prec1);
  C0=rmat_allocate_prec(n,n,prec);
  C1=rmat_allocate_prec(n,n,prec);
  irmat_copy_irmat(n,n,C0,n,C1,n,A0,LDA,A1,LDA);
  //irsolve_lu(n,NRHS,B0,B1,LDB,C0,C1,n,info);
  irsolve_gauss_sweeper(n,NRHS,B0,B1,LDB,C0,C1,n,info);
 
  C0=rmat_free(n,n,C0);
  C1=rmat_free(n,n,C1);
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
 @param[in,out] B0 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in,out] B1 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A0 Coefficient storage, n by n.
 @param[in,out] A1 Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @details The coefficient endpoints A0 and A1 are overwritten by factorization.
 @code{.c}
 irsolve_lu(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see ivec_allocate(), irsolve_lu_decomp(), irsolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief A を LU 分解して代入により A X = B を解く。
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
 @details 分解により係数行列の両端 A0 と A1 を上書きする。
 @code{.c}
 irsolve_lu(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see ivec_allocate(), irsolve_lu_decomp(), irsolve_lu_backsubs(), ivec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void irsolve_lu(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info)
{
  int ret=0,*p0=NULL,*p1=NULL;
  // allocate
  p0=ivec_allocate(n);p1=ivec_allocate(n);
  // LU decomposition
  irsolve_lu_decomp(n,A0,A1,LDA,p0,p1,&ret);
  // solve by A=L*U,L*y=b,U*x=y
  if(ret==0){ irsolve_lu_backsubs(n,NRHS,B0,B1,LDB,A0,A1,LDA,p0,p1); }
  // free
  p0=ivec_free(p0);p1=ivec_free(p1);
  // done
  (*info)=ret;
}


/**
 @if en
 @brief Store an LU factorization and pivot indices.
 @param[in] n Dimension n.
 @param[in,out] A0 Initial data and updated result.
 @param[in,out] A1 Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[out] p0 Lower result bounds.
 @param[out] p1 Upper result bounds.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irsolve_lu_decomp(n, A0, A1, LDA, p0, p1, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), irabs_r(), gt_rr(), irset_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 分解とピボット添字を格納。
 @param[in] n 寸法 n。
 @param[in,out] A0 初期値と更新後の値。
 @param[in,out] A1 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] p0 結果の下端。
 @param[out] p1 結果の上端。
 @param[out] info 求解状態。解の使用前にゼロを確認。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irsolve_lu_decomp(n, A0, A1, LDA, p0, p1, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), irabs_r(), gt_rr(), irset_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void irsolve_lu_decomp(int n, rmulti **A0, rmulti **A1, int LDA, int *p0, int *p1, int *info)
{
  int prec0,prec1,prec,ret=0,i,j,k,l;
  rmulti *a0=NULL,*a1=NULL,*value0=NULL,*value1=NULL;
  //allocate
  prec0=rmat_get_prec_max(n,n,A0,LDA);prec1=rmat_get_prec_max(n,n,A1,LDA);
  prec=MAX2(prec0,prec1);
  a0=rallocate_prec(prec);a1=rallocate_prec(prec);
  value0=rallocate_prec(prec);value1=rallocate_prec(prec);
  // LU分解
  for(k=0; k<n; k++){    
    // pivot select
    irabs_r(value0,value1,MA0(k,k),MA1(k,k));
    for(l=k,j=k+1; j<n; j++){
      irabs_r(a0,a1,MA0(j,k),MA1(j,k));
      if(gt_rr(a0,value0)) { l=j; irset_r(value0,value1,a0,a1); } // value=a
    }
    // エラー処理
    if(ris_zero(value0) || ris_zero(value1)){ ret=l+1; break; }
    p0[k]=l;p1[k]=l;
    // swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	rswap(MA0(k,j),MA0(l,j));
	rswap(MA1(k,j),MA1(l,j));
      }
    }
    // L行列とU行列の作成
    for(i=k+1; i<n; i++){
      irdiv_rr(a0,a1,MA0(i,k),MA1(i,k),MA0(k,k),MA1(k,k));
      // L行列 A(i,k)=a
      irset_r(MA0(i,k),MA1(i,k),a0,a1);
      // U行列 A(i,k+1:end)+=(-a)*A(k,k+1:end)
      for(j=k+1; j<n; j++){
	irsub_mul_rr(MA0(i,j),MA1(i,j),a0,a1,MA0(k,j),MA1(k,j));
      }
    }
  }
  // done
  a0=rmfree(a0);a1=rmfree(a1);
  value0=rmfree(value0);value1=rmfree(value1);
  (*info)=ret;
}
  
/**
 @if en
 @brief Solve in place from LU factors and pivot indices.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B0 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in,out] B1 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in] A0 Coefficient storage, n by n.
 @param[in] A1 Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[in] p0 Input p0.
 @param[in] p1 Input p1.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irsolve_lu_backsubs(n, NRHS, B0, B1, LDB, A0, A1, LDA, p0, p1);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rmat_rows_swap(), irsub_mul_rr(), irset_d(), Golub and Van Loan, Matrix Computations.
 @else
 @brief LU 因子とピボット添字を使い右辺を解で上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B0 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in,out] B1 n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A0 係数行列の領域（n 行 n 列）。
 @param[in] A1 係数行列の領域（n 行 n 列）。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] p0 入力 p0。
 @param[in] p1 入力 p1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irsolve_lu_backsubs(n, NRHS, B0, B1, LDB, A0, A1, LDA, p0, p1);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rmat_rows_swap(), irsub_mul_rr(), irset_d(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void irsolve_lu_backsubs(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *p0, int *p1)
{
  int prec0,prec1,prec,i,j,k;
  rmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL;
  // allocate
  prec0=rmat_get_prec_max(n,NRHS,B0,LDB);prec1=rmat_get_prec_max(n,NRHS,B1,LDB);
  prec=MAX2(prec0,prec1);
  a0=rallocate_prec(prec); a1=rallocate_prec(prec);
  b0=rallocate_prec(prec); b1=rallocate_prec(prec);
  // y=inv(L)*b
  for(k=0; k<n-1; k++){
    // swap b(k)<-> b(p[k])
    rmat_rows_swap(n,NRHS,B0,LDB,k,p0[k]);
    rmat_rows_swap(n,NRHS,B1,LDB,k,p1[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++){
	irsub_mul_rr(MB0(i,j),MB1(i,j),MA0(i,k),MA1(i,k),MB0(k,j),MB1(k,j));
      }
    }
  }
  // x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      irset_d(a0,a1,0,0);
      for(i=k+1; i<n; i++){
	iradd_mul_rr(a0,a1,MA0(k,i),MA1(k,i),MB0(i,j),MB1(i,j));
      }
      irsub_rr(MB0(k,j),MB1(k,j),MB0(k,j),MB1(k,j),a0,a1);
      irdiv_rr(b0,b1,MB0(k,j),MB1(k,j),MA0(k,k),MA1(k,k));
      irset_r(MB0(k,j),MB1(k,j),b0,b1);
    }
  }
  // done
  a0=rmfree(a0);a1=rmfree(a1);
  b0=rmfree(b0);b1=rmfree(b1);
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
 @param[in,out] B0 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in,out] B1 Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A0 Coefficient storage, n by n.
 @param[in,out] A1 Coefficient storage, n by n.
 @param[in] LDA Leading dimension in elements.
 @param[out] info Solver status. Check for zero before using the solution.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irsolve_gauss_sweeper(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), irabs_r(), gt_rr(), Golub and Van Loan, Matrix Computations.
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
 irsolve_gauss_sweeper(n, NRHS, B0, B1, LDB, A0, A1, LDA, info);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), irabs_r(), gt_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void irsolve_gauss_sweeper(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info)
{
  int p0,p1,p2,p3,prec,ret=0,i,j,k,l,rws_size;
  rmulti *a0=NULL,*a1=NULL,*value0=NULL,*value1=NULL;
  rmulti **rws=NULL;
  // allocate
  p0=rmat_get_prec_max(n,NRHS,B0,LDB);
  p1=rmat_get_prec_max(n,NRHS,B1,LDB);
  p2=rmat_get_prec_max(n,n,A0,LDA);
  p3=rmat_get_prec_max(n,n,A1,LDA);
  p0=MAX2(p0,p1);p2=MAX2(p2,p3);
  prec=MAX2(p0,p2);
  a0=rallocate_prec(prec); a1=rallocate_prec(prec);
  value0=rallocate_prec(prec); value1=rallocate_prec(prec);
  rws_size=6; rws=rvec_allocate_prec(rws_size,prec);
  // 上三角化
  for(k=0; k<n; k++){
    // ピボット選択
    irabs_r(value0,value1,MA0(k,k),MA1(k,k));
    for(l=k,j=k+1; j<n; j++){
      irabs_r(a0,a1,MA0(j,k),MA1(j,k));
      if(gt_rr(a0,value0)) { l=j; irset_r(value0,value1,a0,a1); } // value=a
    }
    if(ris_zero(value0)) { ret=l+1; break; } // error
    if(l!=k){
      rmat_rows_swap(n,NRHS,B0,LDB,k,l);          //swap b0(k) <-> b0(l)
      rmat_rows_swap(n,NRHS,B1,LDB,k,l);          //swap b1(k) <-> b1(l)
      rmat_rows_swap(n,n,A0,LDA,k,l);   
      rmat_rows_swap(n,n,A1,LDA,k,l);           //swap A(k,:) <-> A(l,:)
    }
    //軸要素を1にする
    irinv_r(a0,a1,MA0(k,k),MA1(k,k));
    for(j=k; j<n; j++) {
      irmul_rr_ws(MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),a0,a1,MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),rws_size,rws);
    }
    for(j=0; j<NRHS; j++) {
      irmul_rr_ws(MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),a0,a1,MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),rws_size,rws);      
    }
    //軸要素以外が 0 になるように他の列から軸要素の列を引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	irset_r(a0,a1,MA0(i,k),MA1(i,k));
	for(j=k; j<n; j++){
	  irsub_mul_rr_ws(MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),a0,a1,MAT(A0,k,j,LDA),MAT(A1,k,j,LDA),rws_size,rws);	 
	}	
	for(j=0; j<NRHS; j++){
	  irsub_mul_rr_ws(MAT(B0,i,j,LDB),MAT(B1,i,j,LDB),a0,a1,MAT(B0,k,j,LDB),MAT(B1,k,j,LDB),rws_size,rws);	 
	}
      }
    }
  }  
  //後退代入 x=inv(U)*b
  if(ret==0){
    for(k=0; k<NRHS; k++){
      for(i=n-1; i>=0; i--){
	for(j=n-1; j>=i+1; j--){
	  irsub_mul_rr_ws(MAT(B0,i,k,LDB),MAT(B1,i,k,LDB),MAT(A0,i,j,LDA),MAT(A1,i,j,LDA),MAT(B0,j,k,LDB),MAT(B1,j,k,LDB),rws_size,rws);
	}
      }
    }
  }
  // free
  a0=rmfree(a0); a1=rmfree(a1);
  value0=rmfree(value0); value1=rmfree(value1);
  rws=rvec_free(rws_size,rws);
  // done
  (*info)=ret;
}

/** @} */

//EOF



