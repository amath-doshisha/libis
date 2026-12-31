/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 各要素の精度をビットで返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details 検査済みの構造体は各成分の精度欄の最大値を同形の int32 配列に返す。
 *   先頭以外のフィールドの並びは任意。入力を借用し、出力は MATLAB が所有する。
 *   無出力の構造体は共通検証だけで終了する。構造体以外は従来の変換を使う。
 */
void multi_get_prec(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nrhs;
  const mxArray *x=prhs[N0];
  if(mxIsStruct(x)){
    if(!nlhs) return;
    /* validate_input checked the layout, field types and precision bounds. */
    char type;
    int len;
    const char **fields=record_fields(x,&type,&len);
    int parts=len/4;
    int index[4];
    for(int j=0;j<parts;j++) index[j]=mxGetFieldNumber(x,fields[4*j]);
    plhs[0]=mxCreateNumericArray(mxGetNumberOfDimensions(x),mxGetDimensions(x),mxINT32_CLASS,mxREAL);
    int32_t *out=mxGetData(plhs[0]);
    mwSize count=mxGetNumberOfElements(x);
    for(mwIndex i=0;i<count;i++){
      int32_t best=0;
      for(int j=0;j<parts;j++){
        const mxArray *field=mxGetFieldByNumber(x,i,index[j]);
        int32_t p=(int32_t)*(const int64_t *)mxGetData(field);
        if(p>best) best=p;
      }
      out[i]=best;
    }
    return;
  }
  plhs[0]=apply_unary(prhs+N0,libis_array_get_prec,
      "y=multi_get_prec(x): not supported type, or not supported size.");
}
