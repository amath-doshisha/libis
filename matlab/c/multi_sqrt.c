/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 要素ごとに平方根の主値を返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details sqrt の演算引数は x の順。
 * @note 点入力専用。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
void multi_sqrt(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  plhs[0]=apply_unary(prhs+N0,libis_array_sqrt,
      "y=multi_sqrt(x): not supported type, or not supported size.");
}
