/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <setjmp.h>
static jmp_buf env;
static void caught(const char *function,int line)
{
  (void)function;
  (void)line;
  longjmp(env,1);
}
int main(void)
{
  int shape[]={3,2};
  array *a=array_allocate('r',2,shape);
  if(array_eig(a)!=NULL) return 3;
  int cube[]={2,2,2},square[]={2,2};
  array *x=array_allocate('r',3,cube), *y=array_allocate('r',2,square);
  if(array_mrdivide(x,y)!=NULL || array_mrdivide(y,a)!=NULL) return 4;
  array_free(x); array_free(y);
  array_free(a);
  if(file_can_read("%s","missing-libis-test-file")) return 1;
  libis_error_handler prior=libis_set_error_handler(caught);
  if(setjmp(env)!=0) return 5; /* Status APIs must not invoke caught. */
  int m=1,n=1;
  double sample=42;
  void *out=&sample;
  FILE *owned=fopen("retry.bin","wbx");
  if(!owned || fclose(owned)) return 11;
  for(int i=0;i<16;i++){
    if(libis_binary_load("missing-libis-test-file",'d',0,&m,&n,&out)!=1 ||
       out || m || n) return 6;
    if(libis_binary_save("retry.bin",'d',0,1,1,&sample,1)) return 7;
    if(libis_binary_load("retry.bin",'d',0,&m,&n,&out) ||
       !out || m!=1 || n!=1 || *(double *)out!=sample) return 8;
    dvec_free(out);
    out=&sample;
  }
  if(remove("retry.bin")) return 9;
  if(setjmp(env)==0){
    file_can_read("%02048d",1);
    return 2;
  }
  if(libis_set_error_handler(prior)!=caught) return 10;
  return file_can_read("%s","missing-libis-test-file");
}
