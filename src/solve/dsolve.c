/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_dsolve.h"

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
 int result = libis_dsolve(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see dsolve.c, Golub and Van Loan, Matrix Computations.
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
 int result = libis_dsolve(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see dsolve.c, Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_dsolve(int n, int NRHS, double *B, int LDB, double *A, int LDA)
{
  return libis_dsolve_gauss_lu(n,NRHS,B,LDB,A,LDA);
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
 int result = libis_dsolve_gauss_lu(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_free(), libis_dmat_swap_rows(), Golub and Van Loan, Matrix Computations.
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
 int result = libis_dsolve_gauss_lu(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_ivec_allocate(), libis_ivec_free(), libis_dmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_dsolve_gauss_lu(int n, int NRHS, double *B, int LDB, double *A, int LDA)
{
  int i,j,k,l,*p=NULL;
  double h,r;
  //allocate
  p=libis_ivec_allocate(n);
  //LU分解
  for(k=0; k<n; k++){
    //pivot select
    for(h=fabs(MA(k,k)),l=k,j=k+1; j<n; j++){
      if(fabs(MA(j,k))>h){ l=j; h=fabs(MA(j,k)); }
    }
    //エラー処理
    if(h==0){ libis_ivec_free(p); return l+1; }
    p[k]=l;
    //swap A(k,k:end)<-> A(l,k:end)
    if(l!=k){
      for(j=k; j<n; j++){
	h=MA(k,j);
	MA(k,j)=MA(l,j);
	MA(l,j)=h;
      }
   }
    //L行列とU行列の作成
    for(i=k+1; i<n; i++){
      r=MA(i,k)/MA(k,k);
      //L行列 A(i,k)=r
      MA(i,k)=r;
      //U行列 A(i,k+1:end)+=(-r)*A(k,k+1:end)
      for(j=k+1; j<n; j++) MA(i,j)+=-r*MA(k,j);
    }
  }
  //A*x=b -> A=L*U,L*y=b,U*x=y として解く
  //y=inv(L)*b
  for(k=0; k<n-1; k++){
    //swap b(k)<-> b(p[k])
    libis_dmat_swap_rows(n,NRHS,B,LDB,k,p[k]);
    for(i=k+1; i<n; i++){
      for(j=0; j<NRHS; j++) MB(i,j)-=MA(i,k)*MB(k,j);
    }
  }
  //x=inv(U)*y
  for(k=n-1; k>=0; k--){
    for(j=0; j<NRHS; j++){
      for(h=0.0,i=k+1; i<n; i++) h+=MA(k,i)*MB(i,j);
      MB(k,j)-=h;
      MB(k,j)/=MA(k,k);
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
 int result = libis_dsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_dmat_swap_rows(), Golub and Van Loan, Matrix Computations.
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
 int result = libis_dsolve_gauss_sweeper(n, NRHS, B, LDB, A, LDA);
 @endcode
 @see libis_dmat_swap_rows(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_dsolve_gauss_sweeper(int n, int NRHS, double *B, int LDB, double *A, int LDA)
{
  int i,j,k,l;
  double a,value;
  for(k=0; k<n; k++){
    //pivot select
    value=fabs(MA(k,k));
    for(l=k,j=k+1; j<n; j++){
      if(fabs(MA(j,k))>value) {l=j; value=fabs(MA(j,k));}
    }
    if(value==0) return l+1; //エラー処理
    if(l!=k){
      libis_dmat_swap_rows(n,NRHS,B,LDB,k,l); //swap b(k) <-> b(l)
      libis_dmat_swap_rows(n,n,A,LDA,k,l); //swap A(k,:) <-> A(l,:)
    }
    //ガウスの消去法
    //軸要素を1にする
    a=MA(k,k);
    for(j=k; j<n; j++) MA(k,j)/=a;
    for(j=0; j<NRHS; j++) MB(k,j)/=a;
    // ピボット行の倍を下の各行から引く
    for(i=k+1; i<n; i++){
      if(i!=k){
	a=MA(i,k);
	for(j=0; j<n; j++) MA(i,j)-=a*MA(k,j);
	for(j=0; j<NRHS; j++) MB(i,j)-=a*MB(k,j);
      }
    }
  }  
  //後退代入 x=inv(U)*b
  for(k=0; k<NRHS; k++){
    for(i=n-1; i>=0; i--){
      for(j=n-1; j>=i+1; j--) MB(i,k)-=MA(i,j)*MB(j,k);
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
 libis_dsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_dmat_copy(), libis_dmat_sub_mmul_dmat_dmat(), Golub and Van Loan, Matrix Computations.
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
 libis_dsolve_residual(n, NRHS, R, LDR, A, LDA, X, LDX, B, LDB);
 @endcode
 @see libis_dmat_copy(), libis_dmat_sub_mmul_dmat_dmat(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_dsolve_residual(int n, int NRHS, double *R, int LDR, double *A, int LDA, double *X, int LDX, double *B, int LDB)
{
  libis_dmat_copy(n,NRHS,R,LDR,B,LDB);              // R=B
  libis_dmat_sub_mmul_dmat_dmat(n,n,NRHS,R,LDR,A,LDA,X,LDX);  // R=R-A*X
}

//EOF
