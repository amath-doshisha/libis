/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 有限性を要素ごとに返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details isfinite の演算引数は x の順。検査済み構造体の出力ありの場合は全成分の指数欄から判定する。
 */
void multi_isfinite(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nrhs;
  if(nlhs && mxIsStruct(prhs[N0])){
    plhs[0]=record_predicate(prhs[N0],0);
    return;
  }
  plhs[0]=apply_unary(prhs+N0,libis_array_isfinite,
      "y=multi_isfinite(x): not supported type, or not supported size.");
}
