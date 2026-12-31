/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 要素を比較する（等しい）。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details eq の演算引数は x,y の順。
 */
void multi_eq(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  plhs[0]=apply_binary(prhs+N0,libis_array_eq,
      "z=multi_eq(x,y): not supported type, or not supported size.");
}
