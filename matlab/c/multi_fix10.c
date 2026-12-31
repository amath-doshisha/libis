/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include "multi_truncate.h"
/**
 * @brief 10進の指定有効桁数で各成分を零方向に切り捨てる。区間の再格納は外向き。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details fix10 の演算引数は x,digits の順。
 */
void multi_fix10(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  truncate_array(plhs,prhs,10);
}
