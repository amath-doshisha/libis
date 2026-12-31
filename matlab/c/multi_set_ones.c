/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 全要素が1の配列を作る。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details set_ones の演算引数は type,dimensions... の順。
 * 寸法は正方行列の次数、行ベクトル、または個別のスカラー。
 */
void multi_set_ones(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs;
  plhs[0]=make_constant(nrhs-N0,prhs+N0,libis_array_set_ones);
}
