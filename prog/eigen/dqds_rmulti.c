/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdint.h>
#include<math.h>
#include<time.h>
#include<isys.h>
#include "../common/options.h"

#define FILENAME_INPUT "in.bin"
#define FILENAME_INPUT_1 "in_diag1.bin"
#define FILENAME_INPUT_2 "in_diag2.bin"
#define FILENAME_OUTPUT "out_c_multi.bin"
#define RPa(X,Y) ((X)=rallocate_prec(rget_prec(Y)))
#define RF(X) ((X)=rmfree(X))
#define RAP(X, Y, N)   ((X)=rallocate_prec(rvec_get_prec_max(N,Y)))


/*
 *  対称2x2行列[ x1 x3; x3 x2]の固有値lambda1,lambda2を計算
 */

void eig_2x2(rmulti *lambda1, rmulti *lambda2, rmulti *x1, rmulti *x2, rmulti *x3, int mepsprec)
{
  rmulti *eps2=NULL,*a=NULL,*b=NULL,*s=NULL,*t=NULL;
  RPa(a,lambda1);
  RPa(s,lambda1); RPa(t,lambda1); RPa(b,lambda1);
  eps2=rmepsilon(2*mepsprec);
  // swap (x1,x2) as x1>x2
  if(lt_rr(x1,x2)){ rswap(x1,x2); } // x1<x2
  if(le_rr(x3,eps2)){ // x3<=EPS2 　　　　　　　　　　　
    // x3が十分に小さいときは対角成分を固有値とする
    rset_r(lambda1,x1); // lambda1=x1;
    rset_r(lambda2,x2); // lambda2=x2;
  }else{
    ///////////////////////////////
    // t=((x1-x2)+x3)/2;
    ///////////////////////////////
    radd_rr(t,x1,x3);   // a=x1+x3
    rsub_rr(t,t,x2);    // a=a-x2=(x1-x2)+x3
    rdiv_2exp(t,t,1);   // t=((x1-x2)+x3)/2=a/2;

    ///////////////////////////////    
    //s=x2*(x3/t);
    // s=x3/t
    // s*x2
    ///////////////////////////////
    rdiv_rr(s,x3,t);     //s=x3/t
    rmul_rr(s,x2,s);    //s=x2*s=x2*(x3/t)
    ///////////////////////////////
    //if(s<=t){ s=x2*x3/(t*(1+sqrt(1+s/t)))
    ///////////////////////////////
    if(le_rr(s,t)){  
      rdiv_rr(a,s,t);        //a=s/t
      radd_rd(a,a,1.0);      //a=1+a=1+s/t
      rsqrt_r(a,a);          //a=sqrt(a)=sqrt(a+s/t)
      radd_rd(a,a,1.0);      //a=1+a=1+sqrt(1+s/t)
      rmul_rr(a,t,a);        //a=t*a=t*(1+sqrt(1+s/t))
      rmul_rr(b,x2,x3);      //b=x2*x3
      rdiv_rr(s,b,a);        //s=b/a=x2*x3/(t*(1+sqrt(1+s/t)))
    } 
    else    {
      ////////////////////////////////
      //  s=x2*x3/(t+sqrt(t*(t+s))) 
      ////////////////////////////////
      radd_rr(a,t,s);         //a=t+s
      rmul_rr(a,a,t);        //a=t*a=t*(t+s)
      rsqrt_r(a,a);          //a=sqrt(a)=sqrt(t*(t+s))
      radd_rr(a,a,t);        //a=t+a=t+sqrt(t+(t+s))
      rmul_rr(b,x2,x3);      //b=x2*x3
      rdiv_rr(s,b,a);        //s=b/a
    }
    /////////////////////
    //t=x1+(s+x3);
    //////////////////////
    radd_rr(t,s,x3);          //t=s+x3
    radd_rr(t,t,x1);          //t=x1+t=X1+(s+x3)
    rset_r(lambda1,t);        // lambda1=t;
    /////////////////////////////
    //(*lambda2)=x2*(x1/t);
    /////////////////////////////
    rdiv_rr(a,x1,t);          //a=x1/t
    rmul_rr(a,a,x2);          //a=a*x2=x2*(x1/t)
    rset_r(lambda2,a); // lambda2=a=x2*(x1/t)
  }
  RF(a); RF(s); RF(t); RF(eps2);
}
//シフト量Δμの算出
//入力q(対角成分),e(副対角成分)
//出力Δμ
void Js_shift(int k, int m, rmulti *dmu, rmulti **q, rmulti **e, rmulti **W )
{
  int i;
  rmulti *Wmin=NULL,*a=NULL,*b=NULL;
  RPa(Wmin,dmu); RPa(a,dmu);RPa(b,dmu);
  i=k;              //kのコピー
  /////////////////////////////////////
  //W[k]=sqrt(q[k])-(sqrt(e[k]))/2
  ////////////////////////////////////
  rsqrt_r(a,q[k]);         //a=sqrt(q[k])
  rset_r(W[k],a);          //W[k]=a=sqrt(q[k])
  rsqrt_r(a,e[k]);           //a=sqrt(e[k])
  rdiv_2exp(a,a,1);     //a=a/2=(sqrt(e[k]))/2
  rsub_rr(W[k],W[k],a);       //W[k]=W[k]-a=sqrt(q[k])-(sqrt(e))/2
  /////////////////////////////////////////////////////
  k=k+1;
  while(k<m-1){ 
    //////////////////////////////////////////////
    //    W=sqrt(q[k])-(sqrt(e[k-1])+sqrt(e[k]))/2;
    /////////////////////////////////////////////
    rsqrt_r(a,q[k]);             //a=sqrt(q[k])
    rset_r(W[k],a);              //W[k]=a=sqrt(q[k])
    rsqrt_r(a,e[k]);             //a=sqrt(e[k])
    rsqrt_r(b,e[k-1]);           //b=sqrt(e[k-1])
    radd_rr(a,b,a);              //a=b-a=sqrt(e[k-1])+sqrt(e[k])
    rdiv_2exp(a,a,1);            //a=a/2=(sqrt(e[k-1])+sqrt(e[k]))/2
    rsub_rr(W[k],W[k],a);        //W[k]=W[k]-a=sqrt(q[k])-(sqrt(e[k-1])+sqrt(e[k]))/2
    k=k+1;
  }

  //////////////////////////////////////
  //  W[k]=sqrt(q[k])-(sqrt(e[k-1]))/2;
  //////////////////////////////////////
  rsqrt_r(a,q[k]);         //a=sqrt(q[k])
  rset_r(W[k],a);          //W[k]=a=sqrt(q[k])
  rsqrt_r(a,e[k-1]);           //a=sqrt(e[k-1])
  rdiv_2exp(a,a,1);     //a=a/2=(sqrt(e[k-1]))/2
  rsub_rr(W[k],W[k],a);       //W[k]=W[k]-a=sqrt(q[k])-(sqrt(e[k-1]))/2
  rmin_rvec(Wmin,m-i,&W[i]); 
  if(ris_negative(Wmin)){              //Wmin<=0
    rset_zero(Wmin);               //Wmin=0;
  }
  rmul_rr(dmu,Wmin,Wmin);         //dmu=Wmin^2
  RF(Wmin);RF(a);RF(b);
}

int rvec_is_not_finite(int n, rmulti **x)
{
    int i;
    for(i=0; i<n; i++){if(!ris_number(x[i])){ return 1; }}
    return 0;
}

/*
   [入力]
   b: 対角成分サイズm
   a:副対角成分サイズm-1
   [出力]
   lambda:固有値
 */


void reig_dqds_ido(int m, rmulti **lambda, rmulti **b, rmulti **a, int debug, int mepsprec)
{
  int prec=53;
  rmulti *s=NULL,*t=NULL,*eps=NULL;
  // 行列のサイズ
  int m0=m;
  // スケール係数
  rmulti *scale=NULL; 
  // 最大反復回数
  int nmax=m*10000;
  // 反復回数
  int itr=0;
  // 総反復回数
  int n1=0,n2=0;
  int n=0;
  // ループの終了フラグ
  int done=0;
  // 固有値の原点シフト量（時刻t）
  rmulti **mu=NULL;
  // ブロックの左隅の添字番号
  int *mst=NULL;
  // ブロックの幅
  int *width=NULL;
  // 現在のブロック番号
  int now=0;
  // 分割あり=1, 分割なし=0
  int split_flag=1;
  // ブロック探索のループ用
  int kend;
  // ループ用
  int k;
  // dqdsアルゴリズム用のメモリ
  rmulti **q=NULL,**e=NULL,**d=NULL;
  rmulti **q1=NULL,**q2=NULL,**e1=NULL;
  // 固有値の原点シフト量の変化量
  rmulti *dmu=NULL;
  // ジョンソンシフトの計算用のメモリ領域
  rmulti **W=NULL;  
  //allocate
  prec=rvec_get_prec_max(m,lambda);
  eps=rmepsilon(mepsprec);
  //rprint(eps,"eps","f",100);
  s=rallocate_prec(prec);
  t=rallocate_prec(prec);
  scale=rallocate_prec(prec);
  dmu=rallocate_prec(prec);  
   q=rvec_allocate_prec(m,prec);
  q1=rvec_allocate_prec(m,prec);
  q2=rvec_allocate_prec(m,prec);
   d=rvec_allocate_prec(m,prec);
  mu=rvec_allocate_prec(m,prec);
   e=rvec_allocate_prec(m-1,prec);
  e1=rvec_allocate_prec(m-1,prec);
  mst=ivec_allocate(m);
  width=ivec_allocate(m);
  W=rvec_allocate_prec(m,prec);
  //scale係数設定
  rset_one(scale); //scale=1
  rprint(scale,"scale","f",3);
  // 最初のブロックは行列全体
  mst[0]=0;
  width[0]=m;
  // 最初のブロックの固有値の原点シフト量は0にする
  rvec_set_zeros(m,mu);//mu[0]=0;
  rset_zero(dmu);
  // スケーリング    
  rvec_mul_rvec_rscalar(m,b,b,scale);
  rvec_mul_rvec_rscalar(m-1,a,a,scale);
  // 要素を全て２乗
  rvec_mul_rvec_rvec(m-1,a,a,a);
  // 対称行列を非対称化し、LR分解
  k=0;
  rset_r(q[k],b[k]); // q[k]=b[k]
  k++;
  while (k<m){
    rdiv_rr(e[k-1],a[k-1],q[k-1]); // e[k-1]=a[k-1]/q[k-1];
    rsub_rr(q[k],b[k],e[k-1]);     // q[k]=b[k]-e[k-1];
    k++;
  }
  //終了フラグがオフ、かつ最大反復回数までループ
  while(done==0&&n<=nmax){
    //分割　mst[now]~mst[now]+width[now]-1,mst[now]~m
    if(debug>=3) {printf("%d~%d,%d~%d\n",mst[now],mst[now]+width[now]-1,mst[now+1],m);}
    //大まかな流れ//////////////////////////////////////////////////////////////////////////
    // 「今のブロック」＝右下のブロック                                                       //
    // 今のブロックを右下から分割可能か探索し、可能ならば分割をする。                               //
    // 新しいブロックのサイズが1〜2の場合は、固有値を出力し、行列全体を減次をする。再度、分割の探査を行う。//
    // 新しいブロックのサイズが3以上の場合は、探査を終了                                         //
    // 原点シフト量の微笑量を計算　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　　//
    // 相似変換しもう一度分割可能か探索する                                                   //
    /////////////////////////////////////////////////////////////////////////////////////
    while(1){
      // kは一番右下(k==m-1)からブロックの左隅の一つ手前(k==kend)までループ
      if(split_flag==1){ kend=mst[now]+1; }
      else             { kend=MAX2(mst[now]+1,m-2); }
      k=m-1;
      // 今のブロックが分割可能か右下から探索．
      // (1)可能であれば１回だけ分割し，新しいブロックに移る。
      // (2)分割がなければ何もしない。
      while(k>=kend){
	// 分割する？
	rabs_r(s,e[k-1]);
	rabs_r(t,q[k]);
	rmul_rr(t,t,eps);
	if(lt_rr(s,t)||ris_zero(e[k-1])){//fabs(e[k-1])<fabs(q[k])*EPS	
	  // 分割するので強制的にほぼ0を0にする（いらないかも）
	  rset_zero(e[k-1]);          //e[k-1]=0
	  // 新しいブロックの左隅の添字番号
	  mst[now+1]=k;
	  // 新しいブロックの幅
	  width[now+1]=m-k;
	  // 新しいブロックの固有値の原点シフト量を今のブロックのそれからコピー
	  rset_r(mu[now+1],mu[now]);
	  // mu[now+1]=mu[now];
	  // 今のブロックのサイズを下げる
	  width[now]=k-mst[now];
	  if(debug>=3) { printf("[%d~%d]-->[%d~%d]+[%d~%d]\n",mst[now],m-1,mst[now],mst[now+1]-1,mst[now+1],m-1);}
	  // 新しいブロックに移動
	  now=now+1;
	  // 探索を終了
	  break;
	}
	k=k-1;
      }
      // 今のブロックが 1x1 の場合は、固有値を出力し、減次をする
      if(width[now]==1){
	// 固有値を１個のみ計算
 	radd_rr(lambda[m-1],mu[now],q[m-1]);       //lambda[m-1]=mu[now]+q[m-1];
      	if(debug>=2){rprint(lambda[m-1],"lambda[m-1]","f",3);}
	// 行列を１だけ減次する
	m=m-1;
	// 一つ前のブロックに移る
	now=now-1;
	// 反復回数のリセット
	itr=0;
	// 減次したあとで、サイズが0ならば、分割可能かの探索ループを抜けてから、全て終了
	if(m==0){
	  //printf("size is zero. exiting main loop...\n");
	  done=1; // 分割可能かの探索ループを抜けた後に、メインループを抜けだすフラグ
	  break; // 分割可能かの探索ループを抜ける
	}
	// 分割可能かの探索ループの最初に戻る
	continue;
      }
      // 今のブロックが 2x2 の場合は、固有値を出力し、減次をする
      else if(width[now]==2){
	// 固有値を２個のみ計算
       	if(debug>=2){printf("2x2\n");}
	eig_2x2(lambda[m-1],lambda[m-2],q[m-2],q[m-1],e[m-2],mepsprec); 
	radd_rr(lambda[m-1],lambda[m-1],mu[now]);        //lambda[m-1]+=mu[now];
	radd_rr(lambda[m-2],lambda[m-2],mu[now]);        //lambda[m-2]+=mu[now];
	if(debug>=2){
	  printf("(2a)");
	  rprint(lambda[m-1],"lambda[m-1]","f",3);
	}
     	if(debug>=2){
	  printf("(2b)");
	  rprint(lambda[m-2],"lambda[m-2]","f",3);
	}
	// 行列を２だけ減次する
	m=m-2;
	// 一つ前のブロックに移る	
	now=now-1;
	// 反復回数のリセット
	itr=0;
	// 減次したあとで、サイズが0ならば、分割可能かの探索ループを抜けてから、全て終了
	if(m==0){
	  done=1; // 分割可能かの探索ループを抜けた後に、メイんループを抜けだすフラグ
	  break; // 分割可能かの探索ループを抜ける
	}	
	// 分割可能かの探索ループの最初に戻る
	continue;
      }
      // 分割可能かの探索ループを終了
      break;
    }
    // サイズが0ならば主ループを終了
    if(done||m==0){break; }
    // ジョンソンシフト
    Js_shift(mst[now],m,dmu,q,e,W);
    // 次ステップ
    k=mst[now];
    rsub_rr(d[k],q[k],dmu);     //d[k]=q[k]-dmu;
    while (k<m){
      if(k<m-1){ radd_rr(q1[k],d[k],e[k]); }   //q1[k]=d[k]+e[k]
      else if(k==m-1){ rset_r(q1[k],d[k]);}    //q1[k]=d[k]
      if(k<m-1){
	/////////////////////////////////////////////////////////////////
	//e1[k]=(q[k+1]/q1[k])*e[k]; d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
	/////////////////////////////////////////////////////////////////
	rdiv_rr(s,q[k+1],q1[k]);               //s=q[k+1]/q1[k]
	rmul_rr(e1[k],s,e[k]);                 //e1[k]=s*e[k]=(q[k+1]/q1[k])*e[k]
	rmul_rr(d[k+1],s,d[k]);                //d[k+1]=s*d[k]=(q[k+1]/q1[k])*d[k]
	rsub_rr(d[k+1],d[k+1],dmu);            //d[k+1]=s*d[k]=(q[k+1]/q1[k])*d[k]-dmu
      }
      k=k+1;
    }
    //q,eが負の時は、Δμを０として再計算する
    if(rvec_has_negative(m-mst[now],&q[mst[now]])||rvec_is_not_finite(m-mst[now],&q1[mst[now]])||rvec_has_negative(m-mst[now]-1,&e[mst[now]])||rvec_is_not_finite(m-mst[now]-1,&e1[mst[now]])){
      rset_zero(dmu);               //dmu=0; 
      k=mst[now];
      rsub_rr(d[k],q[k],dmu);       //d[k]=q[k]-dmu;
      while(k<m){
	if(k<m-1){ radd_rr(q1[k],d[k],e[k]); }   //q1[k]=d[k]+e[k]
	else if(k==m-1){ rset_r(q1[k],d[k]);}    //q1[k]=d[k]
	if(k<m-1){
	  /////////////////////////////////////////////////////////////////
	  //e1[k]=(q[k+1]/q1[k])*e[k]; d[k+1]=(q[k+1]/q1[k])*d[k]-dmu;
	  /////////////////////////////////////////////////////////////////
	  rdiv_rr(s,q[k+1],q1[k]);               //s=q[k+1]/q1[k]
	  rmul_rr(e1[k],s,e[k]);                 //e1[k]=s*e[k]=(q[k+1]/q1[k])*e[k]
	  rmul_rr(d[k+1],s,d[k]);                //d[k+1]=s*d[k]=(q[k+1]/q1[k])*d[k]
	  rsub_rr(d[k+1],d[k+1],dmu);            //d[k+1]=s*d[k]=(q[k+1]/q1[k])*d[k]-dmu
	}
	k=k+1;
      }
      n1=n1+1;
    }
    rvec_set_rvec(m-mst[now],&q[mst[now]],&q1[mst[now]]);
    rvec_set_rvec(m-1-mst[now],&e[mst[now]],&e1[mst[now]]);
    // 次のステップの固有値の原点シフト量に更新する
    radd_rr(mu[now],mu[now],dmu);        //mu[now]=mu[now]+dmu;
    // 反復回数の更新
    itr=itr+1;
    // 総反復回数の更新
    n=n+1;
  }
  if(debug>=0){
    printf("done=%d\n",done);
    printf("シフト回数 n1=%d ,n2=%d\n",n1,n2);
    printf("総反復回数:%d\n",n);
    printf("固有値１個あたり反復回数の平均:%lf\n",(double)n/m0);
  }
  // 固有値をスケーリングで戻す
  rvec_div_rvec_rscalar(m0,lambda,lambda,scale);
  //解放
  q=rvec_free(m0,q);
  e=rvec_free(m0-1,e);
  d=rvec_free(m0,d);
  width=ivec_free(width);
  mst=ivec_free(mst);
  mu=rvec_free(m0,mu);
  q1=rvec_free(m0,q1);
  q2=rvec_free(m0,q2);
  e1=rvec_free(m0-1,e1);
  W=rvec_free(m0,W);
  RF(s);
  RF(t);
  RF(eps);
  RF(scale);
  RF(dmu);
}

int main(int argc, char *argv[])
{
  char fname_in[1024],fname_out[1024],fname_in_diag1[1024],fname_in_diag2[1024];
  int i,j,prec=53,mepsprec=-1;
  //inputの形式判定用
  int format=0;
  //FILE *fid=NULL;
  //char type[3];
  // 行列のサイズ
  int n=-1;
  // 行列の配列(n,n) -> n*n
  int LDA=-1;
  double *A=NULL;
  double *db=NULL,*da=NULL;
  // 固有値の配列
  rmulti **lambda=NULL;
  double *dlambda=NULL;
  // 対角成分,副対角成分
  rmulti **b=NULL,**a=NULL; 
  //デバッグ用
  int debug=0;
  //時間計測用
  clock_t start,end;
  double diff;         

 
  //デバッグの強さ設定
  LIBIS_FORMAT(fname_in,"%s", FILENAME_INPUT);
  LIBIS_FORMAT(fname_out,"%s",FILENAME_OUTPUT);
  LIBIS_FORMAT(fname_in_diag1,"%s",FILENAME_INPUT_1);
  LIBIS_FORMAT(fname_in_diag2,"%s",FILENAME_INPUT_2);
  i=1;
  while(i<=argc-1){
    if(STR_EQ(argv[i],"-v")){ debug=1; }
    else if(STR_EQ(argv[i],"-vv")){ debug=2; }
    else if(STR_EQ(argv[i],"-vvv")){ debug=3; }
    else if(STR_EQ(argv[i],"-vvvv")){ debug=4; }
    else if(STR_EQ(argv[i],"-vvvvv")){ debug=-1; }
    else if(STR_EQ(argv[i],"-meps")&& i+1<=argc-1){ mepsprec=cli_integer("-meps",argv[++i],2,INT_MAX/2); }
    else if(STR_EQ(argv[i],"-prec") && i+1<=argc-1){ prec=cli_integer("-prec",argv[++i],2,INT_MAX/2); }
    else if(STR_EQ(argv[i],"-in") && i+1<=argc-1){ LIBIS_FORMAT(fname_in,"%s",argv[++i]); }
    else if(STR_EQ(argv[i],"-indiag")){ if(i+2>=argc) return EXIT_FAILURE; LIBIS_FORMAT(fname_in_diag1,"%s",argv[++i]); LIBIS_FORMAT(fname_in_diag2,"%s",argv[++i]); }
    else if(STR_EQ(argv[i],"-out") && i+1<=argc-1){ LIBIS_FORMAT(fname_out,"%s",argv[++i]); }
    else if(STR_EQ(argv[i],"-form") && i+1<=argc-1){ format=cli_integer("-form",argv[++i],0,1);}
    else if(STR_EQ(argv[i],"-option") || cli_help(argv[i])){printf("option:\n debugレベル:-v~-vvvv\n 入出力ファイルの名前の設定:-in,-indiag,-out(-indiag 対角成分 副対角成分)\n 入力形式:-form(行列:0 対角成分と副対角成分:1)\n 精度の設定:-prec\n マシンイプシロンの設定:-meps\n");
      exit(0);}
    else return EXIT_FAILURE;
    i=i+1;
  }
  if(mepsprec==-1){mepsprec=prec;} //マシンイプシロンの設定がなければ精度と同じ値にする
  printf("debug=%d\n",debug);
  printf("prec=%d\n",prec);
  printf("mepsprec=%d\n",mepsprec);
  if(format==1){printf("file %s と %sの対角成分と副対角成分を読み込みます\n",fname_in_diag1,fname_in_diag2);}
  else{printf("file %s の行列を読み込みます\n",fname_in);}
  set_default_prec(prec);
  // input
  if(format==0){   
    A=dmat_bin_load(&LDA,&n,"%s",fname_in);
    if(!A || n<2 || LDA!=n){
      fprintf(stderr,"Expected a square double matrix of order at least 2.\n");
      dmat_free(A);
      return EXIT_FAILURE;
    }
    if(debug>=4){for(i=0; i<n; i++){
	for(j=0; j<n; j++){
	  printf("%lf",MAT(A,i,j,n)); }
	printf("\n"); }}
    printf("n=%d\n",n);
    //allocate
    lambda=rvec_allocate_prec(n,prec);
    dlambda=dvec_allocate(n);
    b=rvec_allocate_prec(n,prec);
    a=rvec_allocate_prec(n-1,prec);
    //initialize
    for(i=0; i<n; i++){ rset_d(b[i],MAT(A,i,i,LDA));}    //b[i]=MAT(A,i,i,n) // init
    for(i=0; i<n-1; i++){ rset_d(a[i],MAT(A,i,i+1,LDA));}    //a[i]=MAT(A,i,i+1,n) // init
    rvec_set_zeros(n,lambda);
  }else{
    //入力が対角成分のみならばそのままb(対角成分)とa(副対角成分)にinputする
    // input
    //initialize
    int off_count=0;
    db=dvec_bin_load(&n,"%s",fname_in_diag1);
    da=dvec_bin_load(&off_count,"%s",fname_in_diag2);
    if(!db || !da || n<2 || off_count!=n-1){
      fprintf(stderr,"Expected diagonal and off-diagonal lengths n and n-1.\n");
      dvec_free(db);
      dvec_free(da);
      return EXIT_FAILURE;
    }
    //allocate
    lambda=rvec_allocate_prec(n,prec);
    dlambda=dvec_allocate(n);
    b=rvec_allocate_prec(n,prec);
    a=rvec_allocate_prec(n-1,prec);
    rvec_set_dvec(n,b,db);
    rvec_set_dvec(n-1,a,da);
    rvec_set_zeros(n,lambda);
    printf("n=%d\n",n);
  }
  // eig
  // dqds
  start=clock();
  reig_dqds_ido(n,lambda,b,a,debug,mepsprec);
  end=clock();
  diff=(double)(end-start)/CLOCKS_PER_SEC;
  printf("計算時間：%.15e [s]\n",diff);
  if(debug>=1){rvec_print(n,lambda,"lambda",'f',15);}
  // output
  dvec_set_rvec(n,dlambda,lambda);
  dvec_bin_save(n,dlambda,"%s",fname_out);
  printf("Saved: '%s'\n",fname_out);
  // done
  A=dmat_free(A);
  db=dvec_free(db);
  da=dvec_free(da);
  dlambda=dvec_free(dlambda);
  lambda=rvec_free(n,lambda);
  b=rvec_free(n,b);
  a=rvec_free(n-1,a);
}
