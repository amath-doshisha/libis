/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_SVEC_H
#define IS_SVEC_H


char **libis_svec_allocate(int n);
char **libis_svec_free(int n, char **x);
void libis_svec_copy(int n, char **y, char **x); // y=x
void libis_svec_set_ivec(int n, char **y, int *x); // y=x
void libis_svec_set_all_d(int n, char **y, double x, char *format); // y=ones(n,1)*x
void libis_svec_set_all(int n, char **y, char *x); // y=ones(n,1)*x

int libis_svec_all_have_any_char(int n, char **x, char *match);

  int libis_svec_max_length(int n, char **x); // y=max(length(x))
int libis_smat_max_length_row(int n, char **A, int LDA, int k); // y=max(length(A(k,:))
int libis_smat_max_length_column(int m, char **A, int LDA, int k); // y=max(length(A(:,k))

void libis_svec_put(int n, char **x, char *sep);
void libis_svec_print(int n, char **x, const char *name);
void libis_smat_print(int m, int n, char **A, int LDA, const char *name);


#endif
