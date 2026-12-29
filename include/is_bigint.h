/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_BIGINT_H
#define IS_BIGINT_H

#include<is_rmulti.h>
#include<is_cmulti.h>

#define BIGINT_DEFAULT_PREC 64

typedef struct { rmulti *num,*den; } bigint_struct;
typedef bigint_struct bigint;

#define BIGINT_NUM(X) (X)->num
#define BIGINT_DEN(X) (X)->den

// allocate and free
bigint *libis_bigint_allocate(void);
bigint *libis_bigint_allocate_int(int num, int den);
bigint *libis_bigint_allocate_str(char *num, char *den);
bigint *libis_bigint_allocate_script(char *str);
bigint *libis_bigint_allocate_clone(bigint *x);
bigint *libis_bigint_free(bigint *x);
void libis_bigint_normalize(bigint *x);
void libis_rgcd_rr(rmulti *gcd, rmulti *m0, rmulti *n0);

// cast
// x=(bigint)value
void libis_rset_bigint(rmulti *x, bigint *value);
void libis_irset_bigint(rmulti *z0, rmulti *z1, bigint *x);
void libis_icset_bigint(cmulti *z0, cmulti *z1, bigint *x);

// init
void libis_bigint_set_nan(bigint *x);
void libis_bigint_set_inf(bigint *x);
void libis_bigint_set_zero(bigint *x);
void libis_bigint_set_one(bigint *x);
void libis_bigint_set_int(bigint *x, int num, int den);
void libis_bigint_set_str(bigint *x, char *num, char *den);
void libis_bigint_set_script(bigint *x, char *str);

// operations
void libis_bigint_clone(bigint *y, bigint *x);          // y=x
void libis_bigint_swap(bigint *x, bigint *y);           // x<->y
void libis_bigint_neg(bigint *y, bigint *x);            // z=-x
void libis_bigint_mul(bigint *z, bigint *x, bigint *y); // z=x*y
void libis_bigint_div(bigint *z, bigint *x, bigint *y); // z=x/y
void libis_bigint_inv(bigint *z, bigint *x);            // z=1/x
void libis_bigint_add(bigint *z, bigint *x, bigint *y); // z=x+y
void libis_bigint_sub(bigint *z, bigint *x, bigint *y); // z=x-y
void libis_bigint_pow_n(bigint *z, bigint *x, int p);   // z=x^p
int libis_bigint_cmp(bigint *x, bigint *y);             // x<=>y
int libis_bigint_is_integer(bigint *x);
int libis_bigint_is_nan(bigint *x);
int libis_bigint_is_inf(bigint *x);
int libis_bigint_is_zero(bigint *x);
int libis_bigint_is_one(bigint *x);
int libis_bigint_is_neg_one(bigint *x);
int libis_bigint_sgn(bigint *x);
int libis_bigint_get_si(bigint *x);
void libis_bigint_get_rmulti(rmulti *z, bigint *x);
void libis_bigint_get_cmulti(cmulti *z, bigint *x);
void libis_bigint_print(bigint *x);

#endif
