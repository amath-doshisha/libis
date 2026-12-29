/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* 2x3 times 3x2, with distinct column strides and untouched padding. */
int main(void)
{
  double a[]={1,4,99, 2,5,99, 3,6,99};
  double b[]={7,9,11,98, 8,10,12,98};
  double c[10];
  for(int i=0;i<10;i++) c[i]=-1;
  libis_dmat_mmul_dmat_dmat(2,3,2,c,5,a,3,b,4);
  if(c[0]!=58 || c[1]!=139 || c[5]!=64 || c[6]!=154) return 1;
  for(int i=0;i<10;i++) if(i%5>=2 && c[i]!=-1) return 2;
  libis_dmat_sub_mmul_dmat_dmat(2,3,2,c,5,a,3,b,4);
  for(int i=0;i<10;i++) if(c[i]!=(i%5<2?0:-1)) return 3;
  return 0;
}
