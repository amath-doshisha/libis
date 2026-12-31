/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 無限大配列を作る。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details set_inf の演算引数は type,dimensions... の順。
 * z,c の虚部はゼロ。公開メソッドは区間型を拒否する。
 */
void multi_set_inf(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs;
  plhs[0]=make_constant(nrhs-N0,prhs+N0,libis_array_set_inf);
}
