/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 倍精度実数または複素数へ変換する。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details get_d の演算引数は x の順。
 * 入力 x は構造体配列に限る。
 */
void multi_get_d(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs;
  if(!IS_STRT(nrhs,prhs,N0)) MATLAB_ERROR("multi_get_d: The 1st-arg should be Struct.");
  plhs[0]=apply_unary(prhs+N0,libis_array_get_double,
      "y=multi_get_d(x): not supported type, or not supported size.");
}
