/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 区間の下端を返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details imulti0 の演算引数は x の順。
 */
void multi_imulti0(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  /* Validation covers both endpoints. Only decode the selected half. */
  if(mxIsStruct(prhs[N0])){
    plhs[0]=array_to_mxArray(read_operand(prhs[N0],0,0));
    return;
  }
  plhs[0]=apply_unary(prhs+N0,libis_array_imulti_lower,
      "y=multi_imulti0(x): not supported type, or not supported size.");
}
