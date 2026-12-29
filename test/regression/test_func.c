/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<limits.h>
#include<stdio.h>
#include<stdlib.h>
#include"isys.h"

#define FR(f) libis_func_retain(f)

  const char *str[]={
    "nan","nan^2","inf","inf^2","0","1","3","-3","(-3)","123","(123)","-123","(-123)","171/13","(171/13)","-171/13",
    "(-171/13)","1/2+1/3", "(1/2)*(1/3)", "(1/2)/(1/3)","123.", "12.34", "0.123", "-0.1","-.1","0^0","0^1","0^2",
    "0^(-2)","1^0","1^2","1^(-2)","2^0","2^2","2^(-2)","(2/3)^2","(2/3)^1","(2/3)^0","(2/3)^(-1)","(2/3)^(-2)","1-1",
    "0.", "1.", "2.-1.", "2.*0.5", "2.^0.","5^(1/2)+2^(1/2)+3^(1/2)+4^(1/2+3/2)","2^(0.5)","2.^(1/2)",
    "2.^(0.5)","#0","#1","#2", "#0^2","#1^(-2)",
    "x","y","x^0","x^12","y^(12)","y^(-12)","(x+y)^(1/2)","(x*y)^2","(x*y)^1","(x*y)^0","(2*x*y)^2",
    "(2*x*y)^1","(2*x*y)^0","(x+x*y)^3","(x*2*y)^2+x*y+(2/3*x*y)^2","(x+x*y)","(x+x*y)^2","(x+x*y)^3","x^x",
    "2*y*(2)*x^2*(-2)*y^3*(-2)*x^5","(-2/3)*x^(-2)*(-3/2)*y^(-3)*x^2*y^3","2/3*x*3*y*(1/2)","2*x*3*sqrt(2)",
    "sqrt(0.)", "sqrt(1.)", "sqrt(2.)", "sqrt(-1.)", "sqrt(-2.)","sqrt(-1)+5","(sqrt(-1)+5)*(3*sqrt(-1)-4)",
    "sqrt(-1.)+5", "(sqrt(-1.)+5)*(3*sqrt(-1)-4)","sqrt(2)+sqrt(-2)+3*sqrt(2)-2*sqrt(-2)",
    "sqrt(2.)+sqrt(-2.)+3*sqrt(2)-2*sqrt(-2)",
    "1+sqrt(2)+1.1+3.3+3/2",
    "1+sqrt(2.)+1.1+3.3+3/2","(3/2)*1.1*1*3.3*sqrt(2)","(3/2)*1.1*1*3.3*sqrt(2.)","sqrt(2)^4*3","sqrt(2)^4*3.",
    "sqrt(2.)^4*3","sqrt(2)^5*3","sqrt(2)^5*3.","sqrt(2.)^5*3","sqrt(2)^(-4)*3","sqrt(2)^(-4)*3.",
    "sqrt(2.)^(-4)*3","sqrt(2)^(-5)*3","sqrt(2)^(-5)*3.","sqrt(2.)^(-5)*3","sqrt(2)*sqrt(2)","sqrt(2)^5*sqrt(2)^3",
    "sqrt(2)^sqrt(2)+sqrt(3)^sqrt(3)","sqrt(2)^sqrt(2)+sqrt(3)^sqrt(3.)",
    "sqrt(2)*sqrt(3)+sqrt(2)*sqrt(4)+sqrt(4)*sqrt(3)+sqrt(5)*sqrt(6)",
    "sqrt(2)*sqrt(3)+sqrt(2)*sqrt(4.)+sqrt(4)*sqrt(3)+sqrt(5)*sqrt(6)",
    "sqrt(2.)^sqrt(2)","sqrt(2)^sqrt(2.)","sqrt(2.)^sqrt(2.)",
    "(1+sqrt(5))*(1+sqrt(3))*(1+sqrt(2))*(1+sqrt(4))*(1+sqrt(1))",
    "(1+sqrt(5))*(1+sqrt(3))*(1+sqrt(2))*(1+sqrt(4.))*(1+sqrt(1))",
    "x+2","x+2.","0.1*x^2", "y+0.5", "0.1*x^2", "0.5*y","sqrt(2)*x+2*x+sqrt(3)*y+3*y",
    "sqrt(2)*x+2.*x+sqrt(3)*y+3.*y","sqrt(-2)*x+2*x+sqrt(3)*y+3*y+sqrt(2)*sqrt(3)*z","sqrt(-2)*x+2.*x+sqrt(3)*y+3.*y",
    "sqrt(-2.)*x+2*x+sqrt(3.)*y+3*y","2*sqrt(2)*x+x+3*sqrt(3)*x+4*sqrt(2)*x+y+5*sqrt(2)*y",
    "x+y", "(x+y)^2", "(x+y)^3", "(x+y)^4", "(x+y)^5", "(x+y)^6","x+1+0+1/2+(-3/2)-x","x-1",
    "expand((x+y)^3)",
    "x-y-x+y+2*x-2*y+z-2*x-3*y-4*z","2*x^2*y+(-3*x^2*y+x)",
    "2*x^2*y+2*x+(-x+x*y^2)-x^2*y","x*y^2*z^3+x^2*y^3*z+x^3*y*z^2",
    "x*y^3*z+y^5+x^2*y^2","x^3*y*z^2+x^2*y^3*z+x*y^2*z^3","x^2*z^2+x*y^2*z+x^3+z^2","3*(x+x*y)","(x+x*y)*(x+y)",
    "x+(y+x^2)*x","(x*(z*(w+v)+(y+x)*(x+y))+1)*(x+y)","(x*2*y*(z+w))^2","((x*2*y*(z+w))^2)^3","x+2*y^2+3*z^3",
    "sqrt(x+y*z)","exp(x+y*z)","log(x+y*z)","sin(x+y*z)","(sin(x+y*z))^2","cos(x+y*z)","tan(x+y*z)","sinh(x+y*z)",
    "cosh(x+y*z)","tanh(x+y*z)","asin(x+y*z)","acos(x+y*z)","atan(x+y*z)","asinh(x+y*z)","acosh(x+y*z)","atanh(x+y*z)",
    "diff(x^x,x)",
    "(x^x)^(-2)",
    "1+x+sin(x*y)+sin(x^2)+cos(x)+cos(y)+(sin(x))^2+(cos(x))^2+2*cos(x)-cos(y)+sqrt(2)*sqrt(3)*(sin(x))^2",
    "(x+y)^2+(x+y)^3+(x+y+z)^2+x^2+(x+y+z)^3+(y+z)^3+(x+y)^2+sqrt(2)*(x+y)^2+sqrt(2)*sqrt(3)*(x+y)^2",
    "(x+2*y)^2+(x+2*y)^3+2*(x+2*y)^2+3*(x+2*y)^3",
    "sqrt(2)+3*sqrt(2)",
    "sqrt(2)*x+sqrt(3)*x+sqrt(2)*x+sqrt(2)*sqrt(3)*x+sqrt(2)*sqrt(3)*y+sqrt(2)*sqrt(3)*z*sin(x)+x^2",
    "(x+y)^2*(x+y)^3","(x+y)^2*(x+y)^3*(x+y)^(x)*(x+y)^5","sin(x)*cos(x)*sin(x)*sin(y)*cos(x)",
    "5+x+y+2*x+3*y+4*x+5*y+x^2+y^2-7*x-9*y+(sqrt(2)*x)^2",
    "5+x+y+x+y", "eval(5+x+y+x+y)",
    "x*sqrt(2)*y*sin(x)*cos(y)",
    "2*x*(x+2*y)","2*x*(x+2*y)+3*y*(y+x)","5./10.","(x^2*y^3)/(x*y^5)","(5*x^2*y^3)/(3*x*y^2)^3",
    "(-1.5e-8)*x", "+1.2e2", "(5e-8)*x", "+2e2", "+2e21", "+2e-128", "2e12", "-2.e-12", "-1e-12",
    "{x,y,z}",
    "{x*y,y*z,z*x}","{x+2*y+3*z,-x-2*y-3*z,x+(1/2)*y+(1/3)*z}","{x+2*y,-x-2*y}",
    "{1/2, 1/3, 1/4, 1/5}","{1/2, 1/sqrt(y), 1/sqrt(x), 1/sqrt(2)}",
    "[1 sqrt(2) 1/3 5]", "[1/sqrt(2) 1/sqrt(3) 1/sqrt(4); 1/sqrt(3) 1 3]",
    "[1 sqrt(-2) 1/3 5]","[1/sqrt(-2) 1/sqrt(3) 1/sqrt(4); 1/sqrt(3) 1 3]",
    "{x,y,z}","{{x,y,z},{2*x,2*y,2*z},{-x,-y,-z}}",
    "[1 2 3]+[4 5 6]","-[1 2 3]","[1 2 3]-[4 5 6]","-[1 2 3]-[4 5 6]",
    "x/y","x/y/z","x*y/z*u/v",
    "grad(x*y^2*z^3*w^4,{x,y,z,w})","grad(x*y^2*z^3*w^4,4)",
    "grad({x+y+z,x*y+y*z+z*x,x*y*z},{x,y,z})",
    "-x","x-y","-x+y","-x-y","1/2-1/3","0.5-0.3","1.5-I","(1/2+I)-(1/3+2*I)","I","i","PI",
    "f(x,y)", "f(u,v)", "f(1,2)",
    NULL};


static func_t *solution_branch(int id, func_t *children)
{
  func_t *node=libis_func_list(3);
  libis_func_aset(node,0,libis_func_var1(id,1));
  libis_func_aset(node,1,id==0 ? libis_func_zero() : libis_func_one());
  libis_func_aset(node,2,children);
  return node;
}
static int check_solution_paths(void)
{
  func_t *roots=libis_func_list(2), *middle=libis_func_list(2), *deep=libis_func_list(1);
  libis_func_aset(deep,0,solution_branch(0,NULL));
  libis_func_aset(middle,0,solution_branch(0,NULL));
  libis_func_aset(middle,1,solution_branch(1,deep));
  libis_func_aset(roots,0,solution_branch(0,NULL));
  libis_func_aset(roots,1,solution_branch(2,middle));
  func_t *paths=libis_func_list_sol_convert_tree(roots);
  int ok=libis_func_asize(paths)==3;
  for(int i=0;ok && i<3;i++){
    func_t *pair=libis_func_aget(paths,i);
    func_t *vars=libis_func_aget(pair,0), *values=libis_func_aget(pair,1);
    ok=libis_func_asize(vars)==i+1 && libis_func_asize(values)==i+1;
    for(int j=0;ok && j<=i;j++){
      int id=(i==1 && j==1) ? 2 : j;
      func_t *expected=libis_func_var1(id,1);
      func_t *value=libis_func_aget(values,j);
      ok=libis_func_cmp(libis_func_aget(vars,j),expected)==0 &&
          (id==0 ? libis_func_is_zero(value) : libis_func_is_one(value));
      libis_func_del(expected);
    }
  }
  libis_func_del(paths);
  return ok;
}

static int check_large_exponent(void)
{
  func_t *n=libis_func_bigint_str("99999999999999999999","1");
  func_t *expr=libis_func_pow(libis_func_var1(0,1),libis_func_retain(n));
  int ok=libis_func_is(expr,"pow") && libis_func_cmp(n,libis_func_aget(expr,1))==0;
  libis_func_del(expr);
  libis_func_del(n);
  return ok;
}

static int check_zero_log_power(void)
{
  for(int real=0; real<=1; real++){
    for(int p=-1; p<=1; p++){
      func_t *a=libis_func_zero();
      if(real) a=libis_func_real_cast(a);
      func_t *expr=libis_func_arg1_new("log",a);
      libis_func_set_power(expr,p);
      func_t *value=libis_func_log_eval(expr);
      int ok=p<0 ? libis_func_is_zero(value) :
             p==0 ? libis_func_is_one(value) : libis_func_is_inf(value);
      libis_func_del(value);
      if(!ok) return 0;
    }
  }
  return 1;
}

static int check_zero_arithmetic(void)
{
  for(int p=-1;p<=1;p++){
    func_t *sum=libis_func_add_new(0);
    libis_func_set_power(sum,p);
    sum=libis_func_add_eval(sum);
    func_t *prod=libis_func_arg2_new("mul",libis_func_zero(),libis_func_var1(0,1));
    libis_func_set_power(prod,p);
    prod=libis_func_mul_eval(prod);
    int ok=libis_func_cmp(sum,prod)==0 &&
      (p<0 ? libis_func_is_inf(sum) : p==0 ? libis_func_is_one(sum) : libis_func_is_zero(sum));
    libis_func_del(sum);
    libis_func_del(prod);
    if(!ok) return 0;
  }
  return 1;
}

static int check_constant_divisor(void)
{
  func_t *x=libis_func_var1(0,1);
  func_t *p=libis_func_add(libis_func_mul(libis_func_bigint_int(2,1),FR(x)),libis_func_bigint_int(4,1));
  func_t *d=libis_func_bigint_int(2,1);
  func_t *expected=libis_func_add(FR(x),FR(d));
  func_t *pair=libis_func_poly_div_q_and_r(FR(p),FR(d));
  func_t *list=libis_func_list(1);
  libis_func_aset(list,0,FR(d));
  func_t *r=libis_func_poly_list_div_r(FR(p),list);
  int ok=libis_func_poly_can_div(p,d) && libis_func_is_zero(r) &&
    libis_func_cmp(libis_func_aget(pair,0),expected)==0 && libis_func_is_zero(libis_func_aget(pair,1));
  libis_func_del(r);
  libis_func_del(pair);
  libis_func_del(expected);
  libis_func_del(d);
  libis_func_del(p);
  libis_func_del(x);
  return ok;
}

static int check_acosh_derivative(void)
{
  func_t *d=libis_func_diff(libis_func_acosh(libis_func_var1(0,1)),libis_func_var1(0,1));
  cmulti *x=libis_callocate(),*y=libis_callocate();
  libis_rset_i(C_R(x),-2);
  libis_rset_i(C_I(x),1);
  libis_c1_func(y,d,x);
  /* The principal derivative at -2+i is in the third quadrant. */
  int ok=mpfr_sgn(C_R(y))<0 && mpfr_sgn(C_I(y))<0;
  libis_cmfree(y);
  libis_cmfree(x);
  libis_func_del(d);
  return ok;
}

static int check_variable_tokens(void)
{
  func_t *f=libis_func_var_script(libis_func_strings_char("#4294967297"));
  func_t *g=libis_func_var_script(libis_func_strings_char("#0^4294967296"));
  func_t *v=libis_func_var1(3,-2);
  libis_func_var_p_clone(v,v);
  func_t *q=libis_func_var_div(libis_func_var1(0,INT_MIN),libis_func_var1(0,INT_MIN));
  func_t *a=libis_func_var_mul(libis_func_var1(1,INT_MAX),libis_func_var1(2,1));
  func_t *b=libis_func_var1(0,INT_MAX);
  int ok=libis_func_is_strings(f) && libis_func_is_strings(g) &&
    libis_func_var_size(v)==1 && libis_func_var_num(v,0)==3 && libis_func_var_pow(v,0)==-2;
  libis_func_del(f);
  libis_func_del(g);
  ok=ok && libis_func_is_one(q) && libis_func_var_cmp_grlex(a,b)>0;
  libis_func_del(q);
  libis_func_del(a);
  libis_func_del(b);
  libis_func_del(v);
  return ok;
}

int main()
{
  int i,n;
  rmulti *ry=NULL;
  cmulti *cy=NULL;
  func_t *f=NULL;

  libis_print_dark_gray(); libis_func_print(libis_func_scope(0)); libis_print_reset(); printf("\n");

  if(!check_variable_tokens()){
    fprintf(stderr,"Incorrect variable parsing or self-copy.\n");
    return 1;
  }
  if(!check_acosh_derivative()){
    fprintf(stderr,"Incorrect branch of the acosh derivative.\n");
    return 1;
  }
  if(!check_constant_divisor()){
    fprintf(stderr,"Incorrect division by a constant.\n");
    return 1;
  }
  if(!check_zero_arithmetic() || !check_large_exponent() || !check_zero_log_power()){
    fprintf(stderr,"Incorrect symbolic exponent evaluation.\n");
    return 1;
  }
  if(!check_solution_paths()){
    fprintf(stderr,"Incorrect symbolic solution paths.\n");
    return 1;
  }

  /* Grouping must preserve the NULL literal without leaking parser nodes. */
  {
    int before=libis_func_new_del_check_sum();
    if(libis_func_struct_del(NULL)!=NULL || libis_func_new_del_check_sum()!=before){
      fprintf(stderr,"Deleting NULL changed the expression allocation balance.\n");
      return 1;
    }
    if(libis_func_script("NULL")!=NULL || libis_func_script("((NULL))")!=NULL ||
       libis_func_new_del_check_sum()!=before){
      fprintf(stderr,"Failed to parse a bare or nested NULL literal.\n");
      return 1;
    }
  }

  for(n=0; str[n]!=NULL; n++) ;
  printf("n=%d\n",n);

  ry=libis_rallocate();
  cy=libis_callocate();

  libis_print_red();  printf("> "); f=libis_func_scriptf_echo("begin(x,y,z,w,v,u)"); libis_print_reset(); printf("\n");
  //libis_print_red();  printf("> "); f=libis_func_scriptf_echo("begin"); libis_print_reset(); printf("\n");
  libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
  f=libis_func_eval(f); libis_func_print(f); printf("\n\n"); f=libis_func_del(f);

  libis_print_red();  printf("> "); f=libis_func_scriptf_echo("f=NULL"); libis_print_reset(); printf("\n");
  //  libis_print_red();  printf("> "); f=libis_func_scriptf_echo("f(a,b)=a^2+3*b^2"); libis_print_reset(); printf("\n");
  //libis_print_red();  printf("> "); f=libis_func_scriptf_echo("f(u,v)=u^2+3*v^2"); libis_print_reset(); printf("\n");
  //libis_print_red();  printf("> "); f=libis_func_scriptf_echo("begin"); libis_print_reset(); printf("\n");
  libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
  f=libis_func_eval(f); libis_func_print(f); printf("\n\n"); f=libis_func_del(f);

  //  libis_print_red(); printf("> "); f=libis_func_scriptf_echo("lx={-2, 1,-1, -2, 3}"); libis_print_reset(); printf("\n"); printf("lx="); libis_func_scriptf("print(lx)"); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
  //  libis_print_red(); printf("> "); f=libis_func_scriptf_echo("rx=[-2. 1. -1. -2. 3.]"); libis_print_reset(); printf("\n"); printf("rx="); libis_func_scriptf("print(rx)"); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
  //  libis_print_red(); printf("> "); f=libis_func_scriptf_echo("cx=[-2. I -1. -2. 3.]"); libis_print_reset(); printf("\n"); printf("cx="); libis_func_scriptf("print(cx)"); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }


  for(i=0; i<n; i++){
    libis_print_red(); printf("> "); f=libis_func_scriptf_echo("%s",str[i]); libis_print_reset(); printf("\n");
    libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
    f=libis_func_eval(f); libis_func_print(f); printf("\n\n"); f=libis_func_del(f);

    libis_print_red(); printf("> "); f=libis_func_scriptf_echo("f%d=%s",i,str[i]); libis_print_reset(); printf("\n");
    libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
    f=libis_func_eval(f); printf("> "); libis_func_print(f); printf("\n"); f=libis_func_del(f);
    printf("f%d=",i); libis_func_eval(libis_func_scriptf("print(f%d)",i)); printf("\n\n");

    //    libis_print_red(); printf("> "); f=libis_func_scriptf_echo("g%d=expand(f%d)",i,i); libis_print_reset(); printf("\n");
    //    libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
    //    f=libis_func_eval(f); printf("> "); libis_func_print(f); printf("\n"); f=libis_func_del(f);
    //    printf("g%d=",i); libis_func_eval(libis_func_scriptf("print(g%d)",i)); printf("\n\n");

    //    libis_print_red(); printf("> "); f=libis_func_scriptf_echo("hx%d=diff(f%d,x)",i,i); libis_print_reset(); printf("\n");
    //    libis_print_yellow(); printf("> "); libis_func_print(f); libis_print_reset(); printf("\n");
    //    f=libis_func_eval(f); printf("> "); libis_func_print(f); printf("\n"); f=libis_func_del(f);
    //    printf("hx%d=",i); libis_func_eval(libis_func_scriptf("print(hx%d)",i)); printf("\n\n");


    //    libis_print_purple(); printf("> "); f=libis_func_scriptf_echo("hy%d=diff(f%d,y)",i,i); libis_print_reset(); printf("\n"); printf("hy%d=",i); libis_func_scriptf("print(hy%d)",i); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
    //    libis_print_purple(); printf("> "); f=libis_func_scriptf_echo("hz%d=diff(f%d,z)",i,i); libis_print_reset(); printf("\n"); printf("hz%d=",i); libis_func_scriptf("print(hz%d)",i); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
    //    libis_print_cyan(); printf("> "); f=libis_func_scriptf_echo("kl%d=f%d(lx)",i,i); libis_print_reset(); printf("\n"); printf("kl%d=",i); libis_func_scriptf("print(kl%d)",i); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
    //    libis_print_green(); printf("> "); f=libis_func_scriptf_echo("kr%d=evalf(f%d(rx))",i,i); libis_print_reset(); printf("\n"); printf("kr%d=",i); libis_func_scriptf("print(kr%d)",i); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
    //    libis_print_green(); printf("> "); f=libis_func_scriptf_echo("kc%d=evalf(f%d(cx))",i,i); libis_print_reset(); printf("\n"); printf("kc%d=",i); libis_func_scriptf("print(kc%d)",i); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f);  }
  }

  libis_print_dark_gray(); libis_func_print(libis_func_scope(0)); libis_print_reset(); printf("\n");
  libis_print_red(); printf("> "); f=libis_func_eval(libis_func_scriptf_echo("end")); libis_print_reset(); printf("\n"); if(f!=NULL){ libis_func_print(f); printf("\n"); f=libis_func_del(f); }
  libis_print_dark_gray(); libis_func_print(libis_func_scope(0)); libis_print_reset(); printf("\n");

  // free
  ry=libis_rmfree(ry);
  cy=libis_cmfree(cy);

  libis_print_red(); printf("> clear\n"); libis_print_reset(); libis_func_clear();
  int balance=libis_func_new_del_check_sum();
  printf("check sum: %d\n",balance);
  return balance!=0;
}
