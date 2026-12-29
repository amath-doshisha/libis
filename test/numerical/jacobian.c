/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* F=(x^2+3y, xy-y^2) at (2,-1). The asymmetric Jacobian detects transposition. */
int main(void)
{
  const long value[]={1,-3}, derivative[]={4,-1,3,4};
  func_eval(func_script("begin(x,y)"));
  func_t *f=func_eval(func_script("{x^2+3*y,x*y-y^2}"));
  func_t *jac=func_eval(func_grad(func_retain(f),func_var1_list(2)));
  rmulti **x=rvec_allocate(2), **y=rvec_allocate(2), **j=rmat_allocate(3,2);
  rset_d(x[0],2);
  rset_d(x[1],-1);
  rset_d(j[2],99);
  rset_d(j[5],99);
  rvec_func_list(2,y,f,2,x);
  rmat_func_list2(2,2,j,3,jac,2,x);
  int failed=0;
  for(int i=0;i<2;i++){
    if(!mpfr_number_p(y[i]) || mpfr_cmp_si(y[i],value[i])){
      fprintf(stderr,"F[%d] mismatch\n",i);
      failed=1;
    }
    for(int row=0;row<3;row++){
      rmulti *actual=j[3*i+row];
      long expected=row==2 ? 99 : derivative[2*i+row];
      if(!mpfr_number_p(actual) || mpfr_cmp_si(actual,expected)){
        fprintf(stderr,"Jacobian[%d,%d] mismatch\n",row,i);
        failed=1;
      }
    }
  }
  rvec_free(2,x);
  rvec_free(2,y);
  rmat_free(3,2,j);
  func_del(f);
  func_del(jac);
  func_clear();
  return failed || func_new_del_check_sum()!=0;
}
