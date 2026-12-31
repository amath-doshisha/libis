/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 実部と任意の虚部から複素配列を作る。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details complex の演算引数は re[,im] の順。
 */
void multi_complex(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nlhs;
  if(nrhs==N0+1)
    plhs[0]=apply_unary(prhs+N0,libis_array_get_complex,
        "y=multi_complex(x): not supported type, or not supported size.");
  else
    plhs[0]=apply_binary(prhs+N0,libis_array_complex_from_parts,
        "z=multi_complex(x,y): not supported type, or not supported size.");
}
