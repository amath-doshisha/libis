/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 最小値を求める。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details min の演算引数は x[,y] の順。
 * x は構造体。複素点の比較は絶対値、偏角の順。
 */
void multi_min(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs;
  plhs[0]=apply_extreme(nrhs-N0,prhs+N0,0);
}
