/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<limits.h>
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
 @param[out] lambda1 Larger eigenvalue.
 @param[out] lambda2 Smaller eigenvalue.
 @param[in] x1 Nonnegative qd entry q[0].
 @param[in] x2 Nonnegative qd entry q[1].
 @param[in] x3 Nonnegative qd entry e[0].
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see libis_rget_prec(), libis_rmepsilon(), libis_rallocate_prec(), libis_lt_rr()
 @else
 @brief dqds 法の 2 次部分問題で二つの固有値を計算。
 @param[out] lambda1 大きい方の固有値。
 @param[out] lambda2 小さい方の固有値。
 @param[in] x1 非負の qd 要素 q[0]。
 @param[in] x2 非負の qd 要素 q[1]。
 @param[in] x3 非負の qd 要素 e[0]。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_sym2x2(lambda1, lambda2, x1, x2, x3);
 @endcode
 @see libis_rget_prec(), libis_rmepsilon(), libis_rallocate_prec(), libis_lt_rr()
 @endif
 */
void libis_reig_sym2x2(rmulti *lambda1, rmulti *lambda2, rmulti *x1, rmulti *x2, rmulti *x3)
{
  int prec;
  rmulti *eps2=NULL,*a=NULL,*s=NULL,*t=NULL;
  prec=MAX2(libis_rget_prec(lambda1),libis_rget_prec(lambda2));
  eps2=libis_rmepsilon(2*prec); // eps2=(2^{-prec})^2
  a=libis_rallocate_prec(prec);
  s=libis_rallocate_prec(prec);
  t=libis_rallocate_prec(prec);
  // swap (x1,x2) as x1>x2
  if(libis_lt_rr(x1,x2)){ rmulti *tmp=x1; x1=x2; x2=tmp; }
  // x3<=eps2
  if(libis_le_rr(x3,eps2)){
    // x3が十分に小さいときは対角成分を固有値とする
    libis_rset_r(lambda2,x2); // lambda2=x2;
    libis_rset_r(lambda1,x1); // lambda1=x1;
  }else{
    // t=((x1-x2)+x3)/2
    libis_rsub_rr(t,x1,x2); libis_radd_rr(t,t,x3); libis_rdiv_2exp(t,t,1);
    // s=x2*(x3/t);
    libis_rdiv_rr(s,x3,t); libis_rmul_rr(s,x2,s);
    // s<=t
    if(libis_le_rr(s,t)){
      // a=t*(1+sqrt(1+s/t))
      libis_rdiv_rr(a,s,t); libis_radd_rd(a,a,1.0); libis_rsqrt_r(a,a); libis_radd_rd(a,a,1.0); libis_rmul_rr(a,t,a);
      // s=x2*x3/a=x2*x3/(t*(1+sqrt(1+s/t))
      libis_rmul_rr(s,x2,x3); libis_rdiv_rr(s,s,a);
    }else{
      // a=t+sqrt(t*(t+s))
      libis_radd_rr(a,t,s); libis_rmul_rr(a,a,t); libis_rsqrt_r(a,a); libis_radd_rr(a,a,t);
      // s=x2*x3/a=x2*x3/(t+sqrt(t*(t+s)))
      libis_rmul_rr(s,x2,x3); libis_rdiv_rr(s,s,a);
    }
    // t=x1+(s+x3);
    libis_radd_rr(t,s,x3); libis_radd_rr(t,t,x1);
    // lambda1=t
    libis_rset_r(lambda1,t);
    // lambda2=x2*(x1/t);
    libis_rdiv_rr(a,x1,t); libis_rmul_rr(a,a,x2); libis_rset_r(lambda2,a);
  }
  // done
  eps2=libis_rmfree(eps2);
  a=libis_rmfree(a);
  s=libis_rmfree(s);
  t=libis_rmfree(t);
}

//シフト量Δμの算出
//入力q(対角成分),e(副対角成分)
//出力Δμ
/**
 @if en
 @brief Compute the Johnson shift for the active dqds block.
 @param[out] dmu Result storage for dmu.
 @param[in] m0 Original order, with 0 ≤ k < m ≤ m0.
 @param[in] k First active index.
 @param[in] m Exclusive upper index.
 @param[in] q Input q.
 @param[in] e Input e.
 @param[out] W Workspace of length m0. Only positions k through m−1 are written.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_johnson_shift(dmu, m0, k, m, q, e, W);
 @endcode
 @see libis_rget_prec(), libis_rallocate_prec(), libis_rsqrt_r(), libis_rdiv_rd(), libis_radd_rr()
 @else
 @brief dqds 法の対象ブロックで Johnson シフトを計算。
 @param[out] dmu 結果 dmu の格納先。
 @param[in] m0 元の次数。0 ≤ k < m ≤ m0 とする。
 @param[in] k 対象区間の先頭添字。
 @param[in] m 対象区間の末尾添字の次の値。
 @param[in] q 入力 q。
 @param[in] e 入力 e。
 @param[out] W 長さ m0 の作業領域。添字 k から m−1 に書き込む。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_johnson_shift(dmu, m0, k, m, q, e, W);
 @endcode
 @see libis_rget_prec(), libis_rallocate_prec(), libis_rsqrt_r(), libis_rdiv_rd(), libis_radd_rr()
 @endif
 */
void libis_reig_johnson_shift(rmulti *dmu, int m0, int k, int m, rmulti **q, rmulti **e, rmulti **W)
{
  int prec,i;
  rmulti *a=NULL,*b=NULL;
  prec=libis_rget_prec(dmu);
  a=libis_rallocate_prec(prec);
  b=libis_rallocate_prec(prec);
  // compute
  for(i=k ; i<=m-1; i++){
    if(m0==1){ libis_rset_zero(a); }
    else if(i==0){
      // a=(0+sqrt(e[i]))/2
      libis_rsqrt_r(a,e[i]); libis_rdiv_rd(a,a,2);
    }else if(i==m0-1){
      // a=(sqrt(e[i-1])+0)/2
      libis_rsqrt_r(a,e[i-1]); libis_rdiv_rd(a,a,2);
    }else{
      // a=(sqrt(e[i-1])+sqrt(e[i]))/2
      libis_rsqrt_r(a,e[i-1]); libis_rsqrt_r(b,e[i]); libis_radd_rr(a,a,b); libis_rdiv_rd(a,a,2);
    }
    // b=sqrt(q[i])
    libis_rsqrt_r(b,q[i]);
    // W[i]=b-a=sqrt(q[i])-(sqrt(e[i-1])+sqrt(e[i]))/2;
    libis_rsub_rr(W[i],b,a);
  }
  libis_rmin_rvec(dmu,m-k,&W[k]);          // dmu=min(W(k:m))
  if(libis_le_rd(dmu,0)){ libis_rset_d(dmu,0);}  // dmu=max(dmu,0)
  libis_rmul_rr(dmu,dmu,dmu);              // dmu=dmu^2
  // done
  a=libis_rmfree(a);
  b=libis_rmfree(b);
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
 @brief Compute eigenvalues of a symmetric positive definite tridiagonal matrix by shifted dqds iteration.
 @param[in] m Dimension m.
 @param[out] lambda m eigenvalues in deflation-dependent order. Unresolved entries remain NaN at the iteration limit.
 @param[in,out] b Diagonal (m entries), scaled in place.
 @param[in,out] a Off-diagonal (m−1 entries), scaled and squared in place. Pass copies to preserve inputs.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_dqds(m, lambda, b, a, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rmepsilon(), libis_rmax_abs_rvec(), libis_rmax2_rr()
 @else
 @brief シフト付き dqds 反復で正定値対称三重対角行列の固有値を求める。
 @param[in] m 寸法 m。
 @param[out] lambda 減次順に依存する固有値 m 個。反復上限に達したとき未確定の要素は NaN。
 @param[in,out] b 対角 m 個。
 @param[in,out] a 副対角 m−1 個。反復の前処理で b をスケールし、a はスケールして二乗する。原値が必要なら複製を渡す。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_dqds(m, lambda, b, a, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rmepsilon(), libis_rmax_abs_rvec(), libis_rmax2_rr()
 @endif
 */
void libis_reig_dqds(int m, rmulti **lambda, rmulti **b, rmulti **a, int debug)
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
  if(m<=0) return;
  if(m==1){ libis_rset_r(lambda[0],b[0]); return; }
  m0=m;
  // 多倍長計算ビット数
  prec=libis_rvec_get_prec_max(m0, lambda);
  // 計算用
  tmp1=libis_rallocate_prec(prec);
  tmp2=libis_rallocate_prec(prec);
  tmp3=libis_rallocate_prec(prec);
  // 最大反復回数
  nmax=m>(INT_MAX-1)/1000 ? INT_MAX-1 : m*1000;
  // 収束判定の微少量 ε
  eps=libis_rmepsilon(prec);
  // スケール係数
  scale=libis_rallocate_prec(prec);
  libis_rmax_abs_rvec(tmp1,m,b); libis_rmax_abs_rvec(tmp2,m-1,a); libis_rmax2_rr(tmp3,tmp1,tmp2); // tmp3=max(abs(b),abs(a))
  if(libis_ris_zero(tmp3)){ libis_rset_one(scale); }else { libis_rtrunc2_r(scale,tmp3,1); } // scale=2^(floor(log2(tmp3))
  if(debug>0){
    mpfr_printf("max(b,a)=%.6Re\n",tmp3);
    mpfr_printf("scale=%.6Re\n",scale);
  }
  // 原点シフトの移動量Δμ
  dmu=libis_rallocate_prec(prec);
  libis_rset_d(dmu,0);
  // dqdsのq変数
  q=libis_rvec_allocate_prec(m,prec);
  q1=libis_rvec_allocate_prec(m,prec);
  libis_rvec_set_zeros(m,q);
  libis_rvec_set_zeros(m,q1);
  // dqdsのd変数
  d=libis_rvec_allocate_prec(m,prec);
  libis_rvec_set_zeros(m,d);
  // ブロックごとのシフトの総量
  mu=libis_rvec_allocate_prec(m,prec);
  libis_rvec_set_zeros(m,mu);
  // dqdsのe変数
  e=libis_rvec_allocate_prec(m-1,prec);
  e1=libis_rvec_allocate_prec(m-1,prec);
  libis_rvec_set_zeros(m-1,e);
  libis_rvec_set_zeros(m-1,e1);
  // ブロックの最初の添え字
  start=libis_ivec_allocate(m);
  libis_ivec_set_zeros(m,start);
  // ブロックの幅
  width=libis_ivec_allocate(m);
  libis_ivec_set_zeros(m,width);
  // 固有値の出力用配列の初期化
  libis_rvec_set_nan(m,lambda);
  // シフト推定の計算用
  W=libis_rvec_allocate_prec(m,prec);
  libis_rvec_set_zeros(m,W);
  // 要素のスケーリング
  libis_rvec_div_rvec_rscalar(m,b,b,scale);   // b=b/scale
  libis_rvec_div_rvec_rscalar(m-1,a,a,scale); // a=a/scale
  // 対称行列を非対称行列へ変換
  libis_rvec_mul_rvec_rvec(m-1,a,a,a);        // a=a*a
  // LR分解 {b,a}→{q,e}
  libis_rset_r(q[0],b[0]); // q[0]=b[0]
  for(k=1; k<m; k++){
    if(libis_ris_zero(a[k-1])) libis_rset_zero(e[k-1]);
    else libis_rdiv_rr(e[k-1],a[k-1],q[k-1]); // e[k-1]=a[k-1]/q[k-1];
    libis_rsub_rr(q[k],b[k],e[k-1]);     // q[k]=b[k]-e[k-1];
  }
  // 最初は行列全体が１つのブロック
  now=0;
  start[now]=0;
  width[now]=m;
  // 最大反復回数まで無限ループ．終了時はbreakで抜け出す．
  libis_rset_d(mu[0],0);
  n=0;
  while(n<=nmax){
    if(debug>=1){
      printf("[%04d/%04d] m=%d, now=%d, width=%d (%d:%d)\n",n,m0-m,m,now,width[now],start[now],m-1);
    }
    k=m-1;
    while(k>=start[now]+1){
      // tmp1=abs(e[k-1])<tmp2=abs(q[k])*eps
      libis_rabs_r(tmp1,e[k-1]);                       // tmp1=abs(e[k-1])
      libis_rabs_r(tmp2,q[k]); libis_rmul_rr(tmp2,tmp2,eps); // tmp2=abs(q[k])*eps
      if(libis_ris_zero(e[k-1]) || libis_lt_rr(tmp1,tmp2)){
        // 分割するので強制的に０にする
        libis_rset_zero(e[k-1]); // e[k-1]=0
        // 新しいブロックの原点シフト量を今のブロックからコピー
        libis_rset_r(mu[now+1],mu[now]); // mu[now+1]=mu[now];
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
      libis_radd_rr(lambda[m-1],mu[now],q[m-1]); // lambda[m-1]=mu[now]+q[m-1];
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
      libis_reig_sym2x2(lambda[m-1],lambda[m-2],q[m-2],q[m-1],e[m-2]);
      libis_radd_rr(lambda[m-1],lambda[m-1],mu[now]); // lambda[m-1]+=mu[now];
      libis_radd_rr(lambda[m-2],lambda[m-2],mu[now]); // lambda[m-2]+=mu[now];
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
    libis_reig_johnson_shift(dmu,m0,start[now],m,q,e,W);
    if(debug>=1){
      libis_rdiv_rr(tmp1,dmu,mu[now]);
      mpfr_printf("    <shift> mu=%.18Re, dmu=%.18Re dmu/mu=%.1Re\n",mu[now],dmu,tmp1);
    }
    // 次のステップの計算
    k=start[now];
    // d[k]=q[k]-dmu;
    libis_rsub_rr(d[k],q[k],dmu);
    while(k<=m-1){
      if(k==m-1){
        // q1[k]=d[k];
        libis_rset_r(q1[k], d[k]);
      }else{
        // q1[k]=d[k]+e[k];
        libis_radd_rr(q1[k], d[k], e[k]);
      }
      if(k<=m-2){
        // e1[k]=(q[k+1]/q1[k])*e[k];
        libis_rdiv_rr(tmp1,q[k+1],q1[k]);
        libis_rmul_rr(e1[k],tmp1,e[k]);
        // d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
        libis_rdiv_rr(tmp1,q[k+1],q1[k]);
        libis_rmul_rr(tmp1,tmp1,d[k]);
        libis_rsub_rr(d[k+1],tmp1,dmu);
      }
      k=k+1;
    }
    // 計算結果が負ならばシフトはなしで再計算
    if(libis_rvec_has_negative(width[now],&q1[start[now]])||
       libis_rvec_has_nonfinite(width[now],&q1[start[now]])||
       libis_rvec_has_negative(width[now]-1,&e1[start[now]])||
       libis_rvec_has_nonfinite(width[now]-1,&e1[start[now]])){
      // シフトを0に設定し直す
      libis_rset_d(dmu,0);
      if(debug>=1){
        libis_rdiv_rr(tmp1,dmu,mu[now]);
        mpfr_printf("    <reset> mu=%.18Re, dmu=%.18Re dmu/mu=%.1Re\n",mu[now],dmu,tmp1);
      }
      // 次のステップを計算をやり直し
      k=start[now];
      // d[k]=q[k]-dmu;
      libis_rsub_rr(d[k],q[k],dmu);
      while(k<=m-1){
        if(k==m-1){
          // q1[k]=d[k];
          libis_rset_r(q1[k], d[k]);
        }else{
          // q1[k]=d[k]+e[k];
          libis_radd_rr(q1[k], d[k], e[k]);
        }
        if(k<=m-2){
          // e1[k]=(q[k+1]/q1[k])*e[k];
          libis_rdiv_rr(tmp1,q[k+1],q1[k]);
          libis_rmul_rr(e1[k],tmp1,e[k]);
          // d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
          libis_rdiv_rr(tmp1,q[k+1],q1[k]);
          libis_rmul_rr(tmp1,tmp1,d[k]);
          libis_rsub_rr(d[k+1],tmp1,dmu);
        }
        k=k+1;
      }
    }
    // 更新
    libis_rvec_set_rvec(width[now],&q[start[now]],&q1[start[now]]);
    libis_rvec_set_rvec(width[now]-1,&e[start[now]],&e1[start[now]]);
    // 固有値の原点シフトの総量を更新
    libis_radd_rr(mu[now],mu[now],dmu); // mu[now]=mu[now]+dmu;
    // 総反復回数の更新
    n=n+1;
  }
  // スケーリング
  libis_rvec_mul_rvec_rscalar(m0,lambda,lambda,scale);  // lambda=lambda*scale
  // done
  scale=libis_rmfree(scale);
  start=libis_ivec_free(start);
  width=libis_ivec_free(width);
  q=libis_rvec_free(m0, q);
  q1=libis_rvec_free(m0, q1);
  e=libis_rvec_free(m0-1, e);
  e1=libis_rvec_free(m0-1, e1);
  d=libis_rvec_free(m0, d);
  W=libis_rvec_free(m0, W);
  mu=libis_rvec_free(m0, mu);
  dmu=libis_rmfree(dmu);
  eps=libis_rmfree(eps);
  tmp1=libis_rmfree(tmp1);
  tmp2=libis_rmfree(tmp2);
  tmp3=libis_rmfree(tmp3);
}
