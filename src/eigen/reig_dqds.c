/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rvec.h"
#include"is_rmat.h"
#include"is_reig.h"
#include"is_reig_dqds.h"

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see rget_prec(), rmepsilon(), rallocate_prec(), lt_rr(), rswap()
 @else
 @brief dqds 法の 2 次部分問題で二つの固有値を計算。
 @param[out] lambda1 結果の上端。
 @param[out] lambda2 結果 lambda2 の格納先。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @param[in] x3 入力 x3。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see rget_prec(), rmepsilon(), rallocate_prec(), lt_rr(), rswap()
 @endif
 */
void reig_sym2x2(rmulti *lambda1, rmulti *lambda2, rmulti *x1, rmulti *x2, rmulti *x3)
{
  int prec;
  rmulti *eps2=NULL,*a=NULL,*s=NULL,*t=NULL;
  prec=MAX2(rget_prec(lambda1),rget_prec(lambda2));
  eps2=rmepsilon(2*prec); // eps2=(2^{-prec})^2
  a=rallocate_prec(prec);
  s=rallocate_prec(prec);
  t=rallocate_prec(prec);
  // swap (x1,x2) as x1>x2
  if(lt_rr(x1,x2)){ rswap(x1,x2); }
  // x3<=eps2
  if(le_rr(x3,eps2)){
    // x3が十分に小さいときは対角成分を固有値とする
    rset_r(lambda2,x2); // lambda2=x2;
    rset_r(lambda1,x1); // lambda1=x1;
  }else{
    // t=((x1-x2)+x3)/2
    rsub_rr(t,x1,x2); radd_rr(t,t,x3); rdiv_2exp(t,t,1);
    // s=x2*(x3/t);
    rdiv_rr(s,x3,t); rmul_rr(s,x2,s);
    // s<=t
    if(le_rr(s,t)){
      // a=t*(1+sqrt(1+s/t))
      rdiv_rr(a,s,t); radd_rd(a,a,1.0); rsqrt_r(a,a); radd_rd(a,a,1.0); rmul_rr(a,t,a);
      // s=x2*x3/a=x2*x3/(t*(1+sqrt(1+s/t))
      rmul_rr(s,x2,x3); rdiv_rr(s,s,a);
    }else{
      // a=t+sqrt(t*(t+s))
      radd_rr(a,t,s); rmul_rr(a,a,t); rsqrt_r(a,a);
      // s=x2*x3/a=x2*x3/(t+sqrt(t*(t+s)))
      rmul_rr(s,x2,x3); rdiv_rr(s,s,a);
    }
    // t=x1+(s+x3);
    radd_rr(t,s,x3); radd_rr(t,t,x1);
    // lambda1=t
    rset_r(lambda1,t);
    // lambda2=x2*(x1/t);
    rdiv_rr(a,x1,t); rmul_rr(a,a,x2); rset_r(lambda2,a);
  }
  // done
  eps2=rmfree(eps2);
  a=rmfree(a);
  s=rmfree(s);
  t=rmfree(t);
}

//シフト量Δμの算出
//入力q(対角成分),e(副対角成分)
//出力Δμ
/**
 @if en
 @brief Compute the Johnson shift for the active dqds block.
 @param[out] dmu Result storage for dmu.
 @param[in] m0 Input m0.
 @param[in] k Input k.
 @param[in] m Dimension m.
 @param[in] q Input q.
 @param[in] e Input e.
 @param[out] W Result storage for W.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_Johnson_shift(dmu, m0, k, m, q, e, W);
 @endcode
 @see rget_prec(), rallocate_prec(), rsqrt_r(), rdiv_rd(), radd_rr()
 @else
 @brief dqds 法の対象ブロックで Johnson シフトを計算。
 @param[out] dmu 結果 dmu の格納先。
 @param[in] m0 入力 m0。
 @param[in] k 入力 k。
 @param[in] m 寸法 m。
 @param[in] q 入力 q。
 @param[in] e 入力 e。
 @param[out] W 結果 W の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_Johnson_shift(dmu, m0, k, m, q, e, W);
 @endcode
 @see rget_prec(), rallocate_prec(), rsqrt_r(), rdiv_rd(), radd_rr()
 @endif
 */
void reig_Johnson_shift(rmulti *dmu, int m0, int k, int m, rmulti **q, rmulti **e, rmulti **W)
{
  int prec,i;
  rmulti *a=NULL,*b=NULL;
  prec=rget_prec(dmu);
  a=rallocate_prec(prec);
  b=rallocate_prec(prec);
  // compute
  for(i=k ; i<=m-1; i++){
    if(i==0){
      // a=(0+sqrt(e[i]))/2
      rsqrt_r(a,e[i]); rdiv_rd(a,a,2);
    }else if(i==m0-1){
      // a=(sqrt(e[i-1])+0)/2
      rsqrt_r(a,e[i-1]); rdiv_rd(a,a,2);
    }else{
      // a=(sqrt(e[i-1])+sqrt(e[i]))/2
      rsqrt_r(a,e[i-1]); rsqrt_r(b,e[i]); radd_rr(a,a,b); rdiv_rd(a,a,2);
    }
    // b=sqrt(q[i])
    rsqrt_r(b,q[i]);
    // W[i]=b-a=sqrt(q[i])-(sqrt(e[i-1])+sqrt(e[i]))/2;
    rsub_rr(W[i],b,a);
  }
  rmin_rvec(dmu,m-k,&W[k]);          // dmu=min(W(k:m))
  if(le_rd(dmu,0)){ rset_d(dmu,0);}  // dmu=max(dmu,0)
  rmul_rr(dmu,dmu,dmu);              // dmu=dmu^2
  // done
  a=rmfree(a);
  b=rmfree(b);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_dqds(m, lambda, b, a, debug);
 @endcode
 @see rvec_get_prec_max(), rallocate_prec(), rmepsilon(), rmax_abs_rvec(), rmax2_rr()
 @else
 @brief 入力因子にシフト付き差分 qd 反復を適用。
 @param[in] m 寸法 m。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] b 入力 b。
 @param[in] a 入力 a。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_dqds(m, lambda, b, a, debug);
 @endcode
 @see rvec_get_prec_max(), rallocate_prec(), rmepsilon(), rmax_abs_rvec(), rmax2_rr()
 @endif
 */
void reig_dqds(int m, rmulti **lambda, rmulti **b, rmulti **a, int debug)
{
  int prec;           // 多倍長計算ビット数
  int k;              // ループ用
  int m0;             // 行列のサイズ
  int n;              // 総反復回数
  int nmax;           // 最大反復回数
  rmulti *scale=NULL; // 要素全体のスケール
  int now=0;          // 現在のブロックの位置
  int *start=NULL;    // ブロックの左上の要素の添字
  int *width=NULL;    // ブロックの幅
  rmulti **q=NULL,**q1=NULL; // dqdsのq変数（サイズ：m）
  rmulti **e=NULL,**e1=NULL; // dqdsのe変数（サイズ：m-1）
  rmulti **d=NULL;           // dqdsのd変数（サイズ：m）
  rmulti **W=NULL;           // ジョンソンシフトの計算用
  rmulti **mu=NULL;          // ブロックごとの原点シフトの総量μ
  rmulti *dmu=NULL;          // 原点シフトの移動量Δμ
  rmulti *eps=NULL;          // 収束判定の微少量ε
  rmulti *tmp1=NULL,*tmp2=NULL,*tmp3=NULL; // 計算用
  // 行列のサイズの保存
  m0=m;
  // 多倍長計算ビット数
  prec=rvec_get_prec_max(m0, lambda);
  // 計算用
  tmp1=rallocate_prec(prec);
  tmp2=rallocate_prec(prec);
  tmp3=rallocate_prec(prec);
  // 最大反復回数
  nmax=m*1000;
  // 束判定の微少量 ε
  eps=rmepsilon(prec);
  // スケール係数
  scale=rallocate_prec(prec);
  rmax_abs_rvec(tmp1,m,b); rmax_abs_rvec(tmp2,m-1,a); rmax2_rr(tmp3,tmp1,tmp2); // tmp3=max(abs(b),abs(a))
  if(ris_zero(tmp3)){ rset_one(scale); }else { rtrunc2_r(scale,tmp3,1); } // scale=2^(floor(log2(tmp3))
  if(debug>0){
    mpfr_printf("max(b,a)=%.6Re\n",tmp3);
    mpfr_printf("scale=%.6Re\n",scale);
  }
  // 原点シフトの移動量Δμ
  dmu=rallocate_prec(prec);
  rset_d(dmu,0);
  // dqdsのq変数
  q=rvec_allocate_prec(m,prec);
  q1=rvec_allocate_prec(m,prec);
  rvec_set_zeros(m,q);
  rvec_set_zeros(m,q1);
  // dqdsのd変数
  d=rvec_allocate_prec(m,prec);
  rvec_set_zeros(m,d);
  // ブロックごとのシフトの総量
  mu=rvec_allocate_prec(m,prec);
  rvec_set_zeros(m,mu);
  // dqdsのe変数
  e=rvec_allocate_prec(m-1,prec);
  e1=rvec_allocate_prec(m-1,prec);
  rvec_set_zeros(m-1,e);
  rvec_set_zeros(m-1,e1);
  // ブロックの最初の添え字
  start=ivec_allocate(m);
  ivec_set_zeros(m,start);
  // ブロックの幅
  width=ivec_allocate(m);
  ivec_set_zeros(m,width);
  // 固有値の出力用配列の初期化
  rvec_set_nan(m,lambda);
  // シフト推定の計算用
  W=rvec_allocate_prec(m,prec);
  rvec_set_zeros(m,W);
  // 要素のスケーリング
  rvec_div_rvec_rscalar(m,b,b,scale);   // b=b/scale
  rvec_div_rvec_rscalar(m-1,a,a,scale); // a=a/scale
  // 対称行列を非対称行列へ変換
  rvec_mul_rvec_rvec(m-1,a,a,a);        // a=a*a
  // LR分解 {b,a}→{q,e}
  rset_r(q[0],b[0]); // q[0]=b[0]
  for(k=1; k<m; k++){
    rdiv_rr(e[k-1],a[k-1],q[k-1]); // e[k-1]=a[k-1]/q[k-1];
    rsub_rr(q[k],b[k],e[k-1]);     // q[k]=b[k]-e[k-1];
  }
  // 最初は行列全体が１つのブロック
  now=0;
  start[now]=0;
  width[now]=m;
  // 最大反復回数まで無限ループ．終了時はbreakで抜け出す．
  rset_d(mu[0],0);
  n=0;
  while(n<=nmax){
    if(debug>=1){
      printf("[%04d/%04d] m=%d, now=%d, width=%d (%d:%d)\n",n,m0-m,m,now,width[now],start[now],m-1);
    }
    k=m-1;
    while(k>=start[now]+1){
      // tmp1=abs(e[k-1])<tmp2=abs(q[k])*eps
      rabs_r(tmp1,e[k-1]);                       // tmp1=abs(e[k-1])
      rabs_r(tmp2,q[k]); rmul_rr(tmp2,tmp2,eps); // tmp2=abs(q[k])*eps
      if(ris_zero(e[k-1]) || lt_rr(tmp1,tmp2)){
        // 分割するので強制的に０にする
        rset_zero(e[k-1]); // e[k-1]=0
        // 新しいブロックの原点シフト量を今のブロックからコピー
        rset_r(mu[now+1],mu[now]); // mu[now+1]=mu[now];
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
      radd_rr(lambda[m-1],mu[now],q[m-1]); // lambda[m-1]=mu[now]+q[m-1];
      if(debug>=1){
        mpfr_printf("    <1x1>     mu=%.18Re\n",mu[now]);
        mpfr_printf("    <1x1> lambda=%.18Re\n",lambda[m-1]);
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
      reig_sym2x2(lambda[m-1],lambda[m-2],q[m-2],q[m-1],e[m-2]);
      radd_rr(lambda[m-1],lambda[m-1],mu[now]); // lambda[m-1]+=mu[now];
      radd_rr(lambda[m-2],lambda[m-2],mu[now]); // lambda[m-2]+=mu[now];
      if(debug>=1){
        mpfr_printf("    <2x2>     mu=%.18Re\n",mu[now]);
        mpfr_printf("    <2x2> lambda=%.18Re\n",lambda[m-1]);
        mpfr_printf("    <2x2> lambda=%.18Re\n",lambda[m-2]);
      }
      m=m-2;
      now=now-1;
      if(m==0){ break; }
      continue;
    }
    // サイズが0ならば主ループを終了
    if(m==0){ break; }
    // ジョンソンシフトで原点シフトの移動量Δμの推定
    reig_Johnson_shift(dmu,m0,start[now],m,q,e,W);
    if(debug>=1){
      rdiv_rr(tmp1,dmu,mu[now]);
      mpfr_printf("    <shift> mu=%.18Re, dmu=%.18Re dmu/mu=%.1Re\n",mu[now],dmu,tmp1);
    }
    // 次のステップの計算
    k=start[now];
    // d[k]=q[k]-dmu;
    rsub_rr(d[k],q[k],dmu);
    while(k<=m-1){
      if(k==m-1){
        // q1[k]=d[k];
        rset_r(q1[k], d[k]);
      }else{
        // q1[k]=d[k]+e[k];
        radd_rr(q1[k], d[k], e[k]);
      }
      if(k<=m-2){
        // e1[k]=(q[k+1]/q1[k])*e[k];
        rdiv_rr(tmp1,q[k+1],q1[k]);
        rmul_rr(e1[k],tmp1,e[k]);
        // d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
        rdiv_rr(tmp1,q[k+1],q1[k]);
        rmul_rr(tmp1,tmp1,d[k]);
        rsub_rr(d[k+1],tmp1,dmu);
      }
      k=k+1;
    }
    // 計算結果が負ならばシフトはなしで再計算
    if(rvec_has_negative(width[now],&q1[start[now]])||
       rvec_has_infinite(width[now],&q1[start[now]])||
       rvec_has_negative(width[now]-1,&e1[start[now]])||
       rvec_has_infinite(width[now]-1,&e1[start[now]])){
      // シフトを0に設定し直す
      rset_d(dmu,0);
      if(debug>=1){
        rdiv_rr(tmp1,dmu,mu[now]);
        mpfr_printf("    <reset> mu=%.18Re, dmu=%.18Re dmu/mu=%.1Re\n",mu[now],dmu,tmp1);
      }
      // 次のステップを計算をやり直し
      k=start[now];
      // d[k]=q[k]-dmu;
      rsub_rr(d[k],q[k],dmu);
      while(k<=m-1){
        if(k==m-1){
          // q1[k]=d[k];
          rset_r(q1[k], d[k]);
        }else{
          // q1[k]=d[k]+e[k];
          radd_rr(q1[k], d[k], e[k]);
        }
        if(k<=m-2){
          // e1[k]=(q[k+1]/q1[k])*e[k];
          rdiv_rr(tmp1,q[k+1],q1[k]);
          rmul_rr(e1[k],tmp1,e[k]);
          // d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
          rdiv_rr(tmp1,q[k+1],q1[k]);
          rmul_rr(tmp1,tmp1,d[k]);
          rsub_rr(d[k+1],tmp1,dmu);
        }
        k=k+1;
      }
    }
    // 更新
    rvec_set_rvec(width[now],&q[start[now]],&q1[start[now]]);
    rvec_set_rvec(width[now]-1,&e[start[now]],&e1[start[now]]);
    // 固有値の原点シフトの総量を更新
    radd_rr(mu[now],mu[now],dmu); // mu[now]=mu[now]+dmu;
    // 総反復回数の更新
    n=n+1;
  }
  // スケーリング
  rvec_mul_rvec_rscalar(m0,lambda,lambda,scale);  // lambda=lambda*scale
  // done
  scale=rmfree(scale);
  start=ivec_free(start);
  width=ivec_free(width);
  q=rvec_free(m0, q);
  q1=rvec_free(m0, q1);
  e=rvec_free(m0-1, e);
  e1=rvec_free(m0-1, e1);
  d=rvec_free(m0, d);
  W=rvec_free(m0, W);
  mu=rvec_free(m0, mu);
  dmu=rmfree(dmu);
  eps=rmfree(eps);
  tmp1=rmfree(tmp1);
  tmp2=rmfree(tmp2);
  tmp3=rmfree(tmp3);
}
