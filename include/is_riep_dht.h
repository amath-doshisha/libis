/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_IS_RIEP_DHT_H
#define ISYS_IS_RIEP_DHT_H

#include<is_rmulti.h>


// QEより行列Aを生成
void libis_riep_dh_toda_qe_to_a(int m, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int debug);
void libis_riep_ext_dh_toda_qe_to_a(int m, int N, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int LDE, int debug);

// 指定固有値よりdhTodaによりTN行列を生成．漸化式は方程式．
void libis_riep_dh_toda_tn(int m, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, rmulti **lambda, rmulti **c, int debug);
void libis_riep_ext_dh_toda_tn(int m, int N, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int LDE, rmulti **lambda, rmulti **c, int debug);
  
#endif




