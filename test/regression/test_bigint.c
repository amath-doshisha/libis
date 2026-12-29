/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

int main(void)
{
  bigint *a,*b,*c=libis_bigint_allocate();
  a=libis_bigint_allocate_int(123456788,6789012);
  b=libis_bigint_allocate_str("505050323232","-303030454545");

  printf("a="); libis_bigint_print(a); printf("\n");
  printf("b="); libis_bigint_print(b); printf("\n");
  libis_bigint_mul(c,a,b); printf("c=a*b="); libis_bigint_print(c); printf("\n");
  libis_bigint_div(c,a,b); printf("c=a/b="); libis_bigint_print(c); printf("\n");
  libis_bigint_inv(c,a); printf("c=1/a="); libis_bigint_print(c); printf("\n");
  libis_bigint_inv(c,b); printf("c=1/b="); libis_bigint_print(c); printf("\n");
  libis_bigint_add(c,a,b); printf("c=a+b="); libis_bigint_print(c); printf("\n");
  libis_bigint_sub(c,a,b); printf("c=a-b="); libis_bigint_print(c); printf("\n");
  libis_bigint_sub(c,b,a); printf("c=b-a="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,0); printf("c=b^0="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,1); printf("c=b^1="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,2); printf("c=b^2="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,3); printf("c=b^3="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,-1); printf("c=b^(-1)="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,-2); printf("c=b^(-2)="); libis_bigint_print(c); printf("\n");
  libis_bigint_pow_n(c,b,-3); printf("c=b^(-3)="); libis_bigint_print(c); printf("\n");

  libis_bigint_mul(a,a,b); printf("a=a*b="); libis_bigint_print(a); printf("\n");
  libis_bigint_add(a,a,b); printf("a=a+b="); libis_bigint_print(a); printf("\n");
  libis_bigint_sub(a,a,b); printf("a=a-b="); libis_bigint_print(a); printf("\n");
  libis_bigint_pow_n(a,a,2); printf("a=a^2="); libis_bigint_print(a); printf("\n");
  libis_bigint_inv(a,a); printf("a=1/a="); libis_bigint_print(a); printf("\n");
  libis_bigint_div(a,a,b); printf("a=a/b="); libis_bigint_print(a); printf("\n");

  libis_bigint_add(a,a,b); printf("a=a+b="); libis_bigint_print(a); printf("\n");


  a=libis_bigint_free(a);
  b=libis_bigint_free(b);
  c=libis_bigint_free(c);

  return 0;
}
