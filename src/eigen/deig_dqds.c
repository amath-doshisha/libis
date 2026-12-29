/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_deig.h"
#include"is_deig_dqds.h"
#include"mt19937ar.h"

/*
 *  2x2の正定値対称行列
 *   [ x1 x3;
 *     x3 x2]
 *  の固有値lambda1,lambda2を計算
 */
/**
 @if en
 @brief Compute the two eigenvalues in a two-by-two dqds step.
 @param[out] lambda1 Upper result bounds.
 @param[out] lambda2 Result storage for lambda2.
 @param[in] x1 Input x1.
 @param[in] x2 Input x2.
 @param[in] x3 Input x3.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see deig_dqds.c
 @else
 @brief dqds 法の 2 次部分問題で二つの固有値を計算。
 @param[out] lambda1 結果の上端。
 @param[out] lambda2 結果 lambda2 の格納先。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @param[in] x3 入力 x3。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see deig_dqds.c
 @endif
 */
void deig_sym2x2(double *lambda1, double *lambda2, double x1, double x2, double x3)
{
  double eps2;
  double tmp,s,t;
  eps2=pow(2,-106); // eps2=(2^-53)^2
  if(x1<x2){ tmp=x1; x1=x2; x2=tmp; }  // swap (x1,x2) as x1>x2
  if(x3<=eps2){
    // x3が十分に小さいときは対角成分を固有値とする
    (*lambda2)=x2;
    (*lambda1)=x1;
  }else{
    t=((x1-x2)+x3)/2;
    s=x2*(x3/t);
    if(s<=t){ s=x2*x3/(t*(1+sqrt(1+s/t))); }
    else    { s=x2*x3/(t+sqrt(t*(t+s))); }
    t=x1+(s+x3);
    (*lambda2)=x2*(x1/t);
    (*lambda1)=t;
  }
}

//シフト量Δμの算出
//入力q(対角成分),e(副対角成分)
//出力Δμ
/**
 @if en
 @brief Compute the Johnson shift for the active dqds block.
 @param[in] m0 Input m0.
 @param[in] k Input k.
 @param[in] m Dimension m.
 @param[in] q Input q.
 @param[in] e Input e.
 @param[out] W Result storage for W.
 @return Compute the Johnson shift for the active dqds block (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `dmu`.
 @code{.c}
 double result = deig_Johnson_shift(m0, k, m, q, e, W);
 @endcode
 @see dmin_dvec()
 @else
 @brief dqds 法の対象ブロックで Johnson シフトを計算。
 @param[in] m0 入力 m0。
 @param[in] k 入力 k。
 @param[in] m 寸法 m。
 @param[in] q 入力 q。
 @param[in] e 入力 e。
 @param[out] W 結果 W の格納先。
 @return dqds 法の対象ブロックで Johnson シフトを計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dmu`。
 @code{.c}
 double result = deig_Johnson_shift(m0, k, m, q, e, W);
 @endcode
 @see dmin_dvec()
 @endif
 */
double deig_Johnson_shift(int m0, int k, int m, double *q, double *e, double *W)
{
  int i;
  double dmu,Wmin=0;
  for(i=k ; i<=m-1; i++){
    if(i==0){
      W[i]=sqrt(q[i])-(0+           sqrt(e[i]))/2;
    }else if(i==m0-1){
      W[i]=sqrt(q[i])-(sqrt(e[i-1])+0         )/2;
    }else{
      W[i]=sqrt(q[i])-(sqrt(e[i-1])+sqrt(e[i]))/2;
    }
  }
  Wmin=dmin_dvec(m-k,&W[k]);
  if(Wmin<=0){ Wmin=0;}
  dmu=Wmin*Wmin;
  return dmu;
}

/*
 [入力]
 b: 対角成分サイズm
 a:副対角成分サイズm-1
 m:行列サイズ
 [出力]
 lambda:固有値
 */
/**
 @if en
 @brief Apply shifted differential qd iteration to the supplied factors.
 @param[in] m Dimension m.
 @param[out] lambda Result storage for lambda.
 @param[in] b Input b.
 @param[in] a Input a.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_dqds(m, lambda, b, a, debug);
 @endcode
 @see dvec_allocate(), dvec_set_zeros(), ivec_allocate(), ivec_set_zeros(), dvec_set_nan()
 @else
 @brief 入力因子にシフト付き差分 qd 反復を適用。
 @param[in] m 寸法 m。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] b 入力 b。
 @param[in] a 入力 a。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_dqds(m, lambda, b, a, debug);
 @endcode
 @see dvec_allocate(), dvec_set_zeros(), ivec_allocate(), ivec_set_zeros(), dvec_set_nan()
 @endif
 */
void deig_dqds(int m, double *lambda, double *b, double *a, int debug)
{
  int k;          // ループ用
  int m0;         // 行列のサイズの保存用
  int n;          // 総反復回数
  int nmax;       // 最大反復回数
  double scale=1; // 要素全体のスケール
  int now=0;      // 現在のブロックの位置
  int *start=NULL;         // ブロックの左上の要素の添字
  int *width=NULL;         // ブロックの幅
  double *q=NULL,*q1=NULL; // dqdsのq変数（サイズ:m）
  double *e=NULL,*e1=NULL; // dqdsのe変数（サイズ:m-1）
  double *d=NULL;          // dqdsのd変数
  double *W=NULL;          // ジョンソンシフトの計算用
  double *mu=NULL;         // ブロックごとの原点シフトの総量μ
  double dmu;              // 原点シフトの移動量Δμ
  double eps=1e-16;        // 収束判定の微小量ε
  double tmp1,tmp2,tmp3;
  // initialize
  if(m<=0) return;
  if(m==1){ lambda[0]=b[0]; return; }
  m0=m;
  // 最大反復回数
  nmax=m*1000;
  // 束判定の微少量 ε
  eps=pow(2,-53);
  // dqdsのq変数
  q=dvec_allocate(m);
  q1=dvec_allocate(m);
  dvec_set_zeros(m,q);
  dvec_set_zeros(m,q1);
  // dqdsのd変数
  d=dvec_allocate(m);
  dvec_set_zeros(m,d);
  // ブロックごとのシフトの総量
  mu=dvec_allocate(m);
  dvec_set_zeros(m,mu);
  // dqdsのe変数
  e=dvec_allocate(m-1);
  e1=dvec_allocate(m-1);
  dvec_set_zeros(m-1,e);
  dvec_set_zeros(m-1,e1);
  // ブロックの最初の添え字
  start=ivec_allocate(m);
  ivec_set_zeros(m,start);
  // ブロックの幅
  width=ivec_allocate(m);
  ivec_set_zeros(m,width);
  // 固有値の出力用配列の初期化
  dvec_set_nan(m,lambda);
  // シフト推定の計算用
  W=dvec_allocate(m);
  dvec_set_zeros(m,W);
  // スケール係数
  tmp1=dmax_abs_dvec(m,b);
  tmp2=dmax_abs_dvec(m-1,a);
  tmp3=MAX2(tmp1,tmp2);
  scale=pow(2,floor(log2(tmp3)));
  // 要素のスケーリング
  dvec_div_dvec_dscalar(m,b,b,scale);   // b=b/scale
  dvec_div_dvec_dscalar(m-1,a,a,scale); // a=a/scale
  // 対称行列を非対称行列へ変換
  dvec_mul_dvec_dvec(m-1,a,a,a);        // a=a*a
  // LR分解 {b,a}→{q,e}
  q[0]=b[0];
  for(k=1; k<m; k++){
    e[k-1]=a[k-1]/q[k-1];
    q[k]=b[k]-e[k-1];
  }
  // 最初は行列全体が１つのブロック
  now=0;
  start[now]=0;
  width[now]=m;
  // 最大反復回数まで無限ループ．終了時はbreakで抜け出す．
  mu[0]=0;
  n=0;
  while(n<=nmax){
    if(debug>=1){
      printf("[%04d/%04d] m=%d, now=%d, width=%d (%d:%d)\n",n,m0-m,m,now,width[now],start[now],m-1);
    }
    k=m-1;
    while(k>=start[now]+1){
      if(e[k-1]==0 || fabs(e[k-1])<fabs(q[k])*eps){
        // 分割するので強制的に０にする
        e[k-1]=0;
        // 新しいブロックの原点シフト量を今のブロックからコピー
        mu[now+1]=mu[now];
        // 新しいブロックの左隅の添字番号
        start[now+1]=k;
        // 今のブロックのサイズを縮小
        width[now]=k-start[now];
        if(debug>=1){
          printf("    [#1] now=%d width=%d (%d:%d)\n",now,width[now],start[now],start[now+1]-1);
        }
        // 次のブロックへ移動
        now++;
        // 新しいブロックの幅
        width[now]=m-k;
        if(debug>=1){
          printf("    [#2] now=%d width=%d (%d:%d)\n",now,width[now],start[now],m-1);
          printf("[+%04d/%04d] m=%d, now=%d, width=%d (%d:%d)\n",n,m0-m,m,now,width[now],start[now],m-1);
        }
        // 分割を終了し，次へ進む
        break;
      }
      k=k-1;
    }
    // 1x1ならば，固有値を１個計算，サイズを１だけ減次，最初に戻る．
    if(width[now]==1){
      // 固有値を1つ計算
      lambda[m-1]=mu[now]+q[m-1];
      if(debug>=1){
        printf("    <1x1>     mu=%.18e\n",mu[now]);
        printf("    <1x1> lambda=%.18e\n",lambda[m-1]);
      }
      // 減次する
      m=m-1;
      // 一つ前のブロックに移動する
      now=now-1;
      // 減次してサイズが０ならループを抜け出す
      if(m==0){ break; }
      // ループの最初に戻る
      continue;
    }
    // 2x2ならば，固有値を２個計算，サイズを２だけ減次，最初に戻る．
    if(width[now]==2){
      // 固有値を２個のみ計算
      deig_sym2x2(&lambda[m-1],&lambda[m-2],q[m-2],q[m-1],e[m-2]);
      lambda[m-1]+=mu[now];
      lambda[m-2]+=mu[now];
      if(debug>=1){
        printf("    <2x2>     mu=%.18e\n",mu[now]);
        printf("    <2x2> lambda=%.18e\n",lambda[m-1]);
        printf("    <2x2> lambda=%.18e\n",lambda[m-2]);
      }
      m=m-2;
      now=now-1;
      if(m==0){ break; }
      continue;
    }
    // サイズが0ならば主ループを終了
    if(m==0){ break; }
    // ジョンソンシフトで原点シフトの移動量Δμの推定
    dmu=deig_Johnson_shift(m0,start[now],m,q,e,W);
    if(debug>=1){
      printf("    <shift> mu=%.18e, dmu=%.18e dmu/mu=%.1e\n",mu[now],dmu,dmu/mu[now]);
    }
    // 次のステップの計算
    k=start[now];
    d[k]=q[k]-dmu;
    while(k<=m-1){
      if(k==m-1){
        q1[k]=d[k];
      }else{
        q1[k]=d[k]+e[k];
      }
      if(k<=m-2){
        e1[k]=(q[k+1]/q1[k])*e[k];
        d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
      }
      k=k+1;
    }
    // 計算結果が負ならばシフトはなしで再計算
    if(dvec_has_negative(width[now],&q1[start[now]])||
       dvec_has_infinite(width[now],&q1[start[now]])||
       dvec_has_negative(width[now]-1,&e1[start[now]])||
       dvec_has_infinite(width[now]-1,&e1[start[now]])){
      // シフトを0に設定し直す
      dmu=0;
      if(debug>=1){
        printf("    <reset> mu=%.18e, dmu=%.18e dmu/mu=%.1e\n",mu[now],dmu,dmu/mu[now]);
      }
      // 次のステップを計算をやり直し
      k=start[now];
      d[k]=q[k]-dmu;
      while(k<=m-1){
        if(k==m-1){
          q1[k]=d[k];
        }else{
          q1[k]=d[k]+e[k];
        }
        if(k<=m-2){
          e1[k]=(q[k+1]/q1[k])*e[k];
          d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
        }
        k=k+1;
      }
    }
    // 更新
    dvec_set_dvec(width[now],&q[start[now]],&q1[start[now]]);
    dvec_set_dvec(width[now]-1,&e[start[now]],&e1[start[now]]);
    // 固有値の原点シフトの総量を更新
    mu[now]=mu[now]+dmu;
    // 総反復回数の更新
    n=n+1;
  }
  // スケーリング
  dvec_mul_dvec_dscalar(m0,lambda,lambda,scale);  // lambda=lambda*scale
  // done
  q=dvec_free(q);
  q1=dvec_free(q1);
  e=dvec_free(e);
  e1=dvec_free(e1);
  d=dvec_free(d);
  mu=dvec_free(mu);
  W=dvec_free(W);
  start=ivec_free(start);
  width=ivec_free(width);
}
