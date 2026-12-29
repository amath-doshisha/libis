/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdint.h>
#include<math.h>
#include<time.h>
#include<isys.h>
#include "../common/options.h"

//入力ファイル名
#define FILENAME_INPUT0 "A0.bin"
#define FILENAME_INPUT1 "A1.bin"
//出力ファイル名
#define FILENAME_OUTPUT "lambda.bin"
#define FILENAME_OUTPUT_TIME "lambda_time.txt"

int main(int argc, char *argv[]){
    int i;
    //デバッグレベル
    int debug=0;
    // 多倍長使用ビット数
    int prec=53;
    // 行列のサイズ
    int n=-1,m=-2;
    // 対角成分
    double *A0=NULL;
    rmulti **mA0=NULL;
    // 副対角成分
    double *A1=NULL;
    rmulti **mA1=NULL;
    // 固有値
    double *lambda=NULL;
    rmulti **mlambda=NULL;
    // 計算時間
    clock_t t0,t1;
    double time;
    // オプションの確認
    i=1;
    while(i<argc){
        if(cli_help(argv[i])){ puts("eig_dqds [-prec bits] [-nv|-v|-vv|-vvv|-vvvv] reads A0.bin and A1.bin"); return 0; }
        else if(STR_EQ(argv[i],"-prec") && i+1<argc){ prec=cli_integer("-prec",argv[++i],2,INT_MAX/2); }
        else if(STR_EQ(argv[i],"-nv")){ debug=0; }
        else if(STR_EQ(argv[i],"-v")){ debug=1; }
        else if(STR_EQ(argv[i],"-vv")){ debug=2; }
        else if(STR_EQ(argv[i],"-vvv")){ debug=3; }
        else if(STR_EQ(argv[i],"-vvvv")){ debug=4; }
        else return EXIT_FAILURE;
        i++;
    }
    if(prec<2) return EXIT_FAILURE;
    if(debug>=1){
        printf("debug=%d\n",debug);
        printf("prec=%d\n",prec);
    }
    // 読み込み
    if(debug>=1){ printf("Loading '%s'...\n",FILENAME_INPUT0); }
    A0=libis_dvec_bin_load(&n,"%s",FILENAME_INPUT0);
    if(A0==NULL){ printf("Error! Can't open the file '%s'\n",FILENAME_INPUT0); exit(EXIT_FAILURE); }
    if(debug>=1){ printf("Loaded: '%s', size=%d\n",FILENAME_INPUT0,n); }
    A1=libis_dvec_bin_load(&m,"%s",FILENAME_INPUT1);
    if(A1==NULL){ printf("Error! Can't open the file '%s'\n",FILENAME_INPUT1); exit(EXIT_FAILURE); }
    if(debug>=1){ printf("Loaded: '%s', size=%d\n",FILENAME_INPUT1,m); }
    if(n-1!=m){ printf("Error! size(A0)=%d, size(A1)=%d.\n",n,m); exit(EXIT_FAILURE); }
    if(debug>=2){
        libis_dvec_print(n,A0,"A0",'e',16);
        libis_dvec_print(n-1,A1,"A1",'e',16);
    }
    //メモリ割り当て
    lambda=libis_dvec_allocate(n);
    libis_dvec_set_nan(n,lambda);
    // tick
    t0=clock();
    // dqds
    if(prec==53){
        if(debug>=1){ printf("Computing deig_dqds(A0,A1)...\n"); }
        libis_deig_dqds(n,lambda,A0,A1,debug-1);
    }else{
        if(debug>=1){ printf("Computing reig_dqds(A0,A1) with prec=%d...\n",prec); }
        mA0=libis_rvec_allocate_prec(n,prec);
        mA1=libis_rvec_allocate_prec(n-1,prec);
        mlambda=libis_rvec_allocate_prec(n,prec);
        libis_rvec_set_nan(n,mlambda);
        libis_rvec_set_dvec(n,mA0,A0);
        libis_rvec_set_dvec(n-1,mA1,A1);
        libis_reig_dqds(n,mlambda,mA0,mA1,debug-1);
        libis_dvec_set_rvec(n,lambda,mlambda);
    }
    // tock
    t1=clock();
    time=((double)(t1-t0))/CLOCKS_PER_SEC;
    if(debug>=1){
        printf("done.\n");
        printf("Time(sec.): %.6f\n",time);
    }
    // sort
    libis_dvec_sort(n,lambda,NULL);
    if(debug>=2){
        libis_dvec_print(n,lambda,"lambda",'e',16);
    }
    // ファイル出力
    if(debug>=1){ printf("Saving '%s'...\n",FILENAME_OUTPUT); }
    libis_dvec_bin_save(n,lambda,"%s",FILENAME_OUTPUT);
    if(debug>=1){ printf("Saved: '%s', size=%d\n",FILENAME_OUTPUT,n); }
    if(debug>=1){ printf("Saving '%s'...\n",FILENAME_OUTPUT_TIME); }
    FILE *fid;
    if((fid=fopen(FILENAME_OUTPUT_TIME,"w"))==NULL){
        printf("Can't open the file '%s'\n",FILENAME_OUTPUT_TIME);
        exit(EXIT_FAILURE);
    }
    int failed=fprintf(fid,"%.6f\n",time)<0;
    if(fclose(fid) || failed){
        fprintf(stderr,"Cannot save %s.\n",FILENAME_OUTPUT_TIME);
        return EXIT_FAILURE;
    }
    if(debug>=1){ printf("Saved: '%s', size=%d\n",FILENAME_OUTPUT_TIME,n); }
    // 解放
    lambda=libis_dvec_free(lambda);
    A0=libis_dvec_free(A0);
    A1=libis_dvec_free(A1);
    mlambda=libis_rvec_free(n,mlambda);
    mA0=libis_rvec_free(n,mA0);
    mA1=libis_rvec_free(n-1,mA1);
    return 0;
}
