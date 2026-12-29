/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_zmat.h"
#include"is_zsolve.h"
#include"is_dcomplex.h"

#define MA(I,J) (MAT(A,(I),(J),LDA))
#define MB(I,J) (MAT(B,(I),(J),LDB))
#define MC(I,J) (MAT(C,(I),(J),LDC))

/**
 @if en
 @brief Solve A X = B and overwrite the right-hand sides.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Square coefficient matrix of order n, overwritten during elimination.
 @param[in] LDA Leading dimension in elements.
 @return Zero on success. A positive result is the one-based index of the zero pivot. Discard partial results.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_zsolve(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see zsolve.c, Golub and Van Loan, Matrix Computations.
 @else
 @brief A X = B を解いて右辺に上書き。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 消去の過程で上書きされる n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @return 成功なら 0。正の値はゼロピボットの位置（1 始まり）。失敗時は途中結果を使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zsolve(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see zsolve.c, Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_zsolve(int n, int NRHS, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  return libis_zsolve_gauss_lu(n,NRHS,B,LDB,A,LDA);
}

/**
 @if en
 @brief Use pivoted LU elimination to solve A X = B.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Square coefficient matrix of order n, overwritten during elimination.
 @param[in] LDA Leading dimension in elements.
 @return Zero on success. A positive result is the one-based index of the zero pivot. Discard partial results.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_zsolve_gauss_lu(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_free(), libis_zmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ピボット選択付き LU 消去で A X = B を解く。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 消去の過程で上書きされる n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @return 成功なら 0。正の値はゼロピボットの位置（1 始まり）。失敗時は途中結果を使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zsolve_gauss_lu(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_free(), libis_zmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_zsolve_gauss_lu(int n, int NRHS, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j,k,l,*p=NULL;
  double value,foo;
  dcomplex a,b;
  //allocate
  p=libis_ivec_allocate(n);
  //LU分解
  for(k=0; k<n; k++){
    //pivot select
    value=hypot(Z_R(MA(k,k)),Z_I(MA(k,k)));
    for(l=k,j=k+1; j<n; j++){
      foo=hypot(Z_R(MA(j,k)),Z_I(MA(j,k)));
      if(foo>value) { l=j; value=foo; }
    }
    //エラー処理
    if(value==0){ libis_ivec_free(p); return l+1; }
    p[k]=l;
    //swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	a=MA(k,j);
	MA(k,j)=MA(l,j);
	MA(l,j)=a;
      }
    }
    //L行列とU行列の作成
    for(i=k+1; i<n; i++){
      a=libis_zdiv_zz(MA(i,k),MA(k,k));
      //L行列 A(i,k)=a
      MA(i,k)=a;
      //U行列 A(i,k+1:end)+=(-a)*A(k,k+1:end)
      for(j=k+1; j<n; j++){
	Z_SUB_TIMES(MA(i,j),a,MA(k,j));
      }
    }
  }
  //A*x=b -> A=L*U,L*y=b,U*x=y として解く
  //y=inv(L)*b
  for(k=0; k<n-1; k++){
    //swap b(k)<-> b(p[k])
    libis_zmat_swap_rows(n,NRHS,B,LDB,k,p[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++){
	Z_SUB_TIMES(MB(i,j),MA(i,k),MB(k,j));
      }
    }
  }
  //x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      Z_SET(a,0,0);
      for(i=k+1; i<n; i++){
	Z_ADD_TIMES(a,MA(k,i),MB(i,j));
      }
      Z_SUB(MB(k,j),a);
      b=libis_zdiv_zz(MB(k,j),MA(k,k));
      MB(k,j)=b;
    }
  }
  //free
  p=libis_ivec_free(p);
  return 0;
}

/**
 @if en
 @brief Normalize the pivot row, subtract multiples of it from subsequent rows and perform back substitution.
 @param[in] n Dimension n.
 @param[in] NRHS Number of right-hand sides.
 @param[in,out] B Right-hand sides of shape n by NRHS. Holds solutions on success.
 @param[in] LDB Leading dimension in elements.
 @param[in,out] A Square coefficient matrix of order n, overwritten during elimination.
 @param[in] LDA Leading dimension in elements.
 @return Zero on success. A positive result is the one-based index of the zero pivot. Discard partial results.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_zsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_zmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ピボット行を正規化し、その倍を下の各行から引いて消去した後、後退代入する。
 @param[in] n 寸法 n。
 @param[in] NRHS 右辺の列数。
 @param[in,out] B n 行 NRHS 列の右辺。成功時に解で上書き。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in,out] A 消去の過程で上書きされる n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @return 成功なら 0。正の値はゼロピボットの位置（1 始まり）。失敗時は途中結果を使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_zmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_zsolve_gauss_sweeper(int n, int NRHS, dcomplex *B, int LDB, dcomplex *A, int LDA)
{
  int i,j,k,l;
  dcomplex a,b;
  double value,foo;
  for(k=0; k<n; k++){
    //pivot select
    value=hypot(Z_R(MA(k,k)),Z_I(MA(k,k)));
    for(l=k,j=k+1; j<n; j++){
      foo=hypot(Z_R(MA(j,k)),Z_I(MA(j,k)));
      if(foo>value) { l=j; value=foo; }
    }
    if(value==0) return l+1; // error
    if(l!=k){
      libis_zmat_swap_rows(n,NRHS,B,LDB,k,l); //swap b(k) <-> b(l)
      libis_zmat_swap_rows(n,n,A,LDA,k,l);    //swap A(k,:) <-> A(l,:)
    }
    //軸要素を1にする
    a=MA(k,k);
    for(j=k; j<n; j++){
      b=libis_zdiv_zz(MA(k,j),a);
      MA(k,j)=b;
    }
    for(j=0; j<NRHS; j++){
      b=libis_zdiv_zz(MB(k,j),a);
      MB(k,j)=b;
    }
    // ピボット行の倍を下の各行から引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	a=MA(i,k);
	for(j=0; j<n; j++){
	  Z_SUB_TIMES(MA(i,j),a,MA(k,j));
	}
	for(j=0; j<NRHS; j++){
	  Z_SUB_TIMES(MB(i,j),a,MB(k,j));
	}
      }
    }
  }  
  //後退代入 x=inv(U)*b
  for(k=0; k<NRHS; k++){
    for(i=n-1; i>=0; i--){
      for(j=n-1; j>=i+1; j--){
	Z_SUB_TIMES(MB(i,k),MA(i,j),MB(j,k));
      }
    }
  }
  return 0;
}


// R=B-A*X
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_zmat_copy(), libis_zmat_sub_mmul_zmat_zmat(), Golub and Van Loan, Matrix Computations.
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_zmat_copy(), libis_zmat_sub_mmul_zmat_zmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_zsolve_residual(int n, int NRHS, dcomplex *R, int LDR, dcomplex *A, int LDA, dcomplex *X, int LDX, dcomplex *B, int LDB)
{
  libis_zmat_copy(n,NRHS,R,LDR,B,LDB);              // R=B
  libis_zmat_sub_mmul_zmat_zmat(n,n,NRHS,R,LDR,A,LDA,X,LDX);  // R=R-A*X
}

//EOF
