/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 実部の符号を int32 配列で返す。区間は中点を用いる。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details get_sign の演算引数は x の順。
 */
void multi_get_sign(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  plhs[0]=apply_unary(prhs+N0,libis_array_get_sign,
      "y=multi_get_sign(x): not supported type, or not supported size.");
}
