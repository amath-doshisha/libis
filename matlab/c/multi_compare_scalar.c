/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief スカラー区間を展開用に複製せず、左右の順序を保って比較する。
 * @details compare_scalar(x,y,mode) は少なくとも一方がスカラー。モードは
 *   compare_bounds と同じ。非スカラー側の形状で論理配列を返す。
 */
static void multi_compare_scalar(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs;
  plhs[0]=compare_intervals(nrhs,prhs,1);
}
