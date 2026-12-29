/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <is_print.h>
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
  FILE *colors=tmpfile();
  if(!colors) return 20;
  libis_fprint_color(colors,COLOR_RED);
  libis_fprint_color(colors,COLOR_LIGHT_BLUE);
  libis_fprint_color(colors,-1);
  libis_fprint_color(colors,COLOR_RESET);
  rewind(colors);
  const char expected[]="\033[31m\033[1;34m\033[0m";
  char bytes[sizeof expected];
  if(fread(bytes,1,sizeof bytes,colors)!=sizeof expected-1 ||
     memcmp(bytes,expected,sizeof expected-1) || fclose(colors)) return 21;
  int shape[]={3,2};
  array *a=libis_array_allocate('r',2,shape);
  if(libis_array_eig(a)!=NULL) return 3;
  int cube[]={2,2,2},square[]={2,2};
  array *x=libis_array_allocate('r',3,cube), *y=libis_array_allocate('r',2,square);
  if(libis_array_mrdivide(x,y)!=NULL || libis_array_mrdivide(y,a)!=NULL) return 4;
  libis_array_free(x); libis_array_free(y);
  libis_array_free(a);
  if(libis_file_can_read("%s","missing-libis-test-file")) return 1;
  libis_error_handler prior=libis_set_error_handler(caught);
  unsigned long key=1;
  libis_init_genrand(5489UL);
  if(setjmp(env)==0){ libis_init_by_array(NULL,1); return 17; }
  if(setjmp(env)==0){ libis_init_by_array(&key,0); return 18; }
  if(libis_genrand_int32()!=3499211612UL) return 19;
  array *empty=libis_array_allocate('d',0,NULL);
  array *scalar=libis_array_allocate_scalar('d');
  int index[3]={0};
  if(!libis_array_is_empty(empty) || libis_array_is_scalar(empty) ||
     !libis_array_is_scalar(scalar) || libis_array_same_dim_check(empty,scalar) ||
     libis_array_compatible_dim_check(scalar,empty) ||
     libis_array_get_position(index,empty)!=-1) return 12;
  if(setjmp(env)==0){ libis_array_get_index(index,empty,0); return 13; }
  libis_array_free(empty); libis_array_free(scalar);
  int dims[]={2,3,4};
  array *grid=libis_array_allocate('d',3,dims);
  for(int t=0;t<24;t++){
    libis_array_get_index(index,grid,t);
    if(index[0]!=t%2 || index[1]!=t/2%3 || index[2]!=t/6 ||
       libis_array_get_position(index,grid)!=t) return 14;
  }
  index[0]=2;
  if(libis_array_get_position(index,grid)!=-1) return 15;
  if(setjmp(env)==0){ libis_array_get_index(index,grid,24); return 16; }
  libis_array_free(grid);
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
    libis_dvec_free(out);
    out=&sample;
  }
  if(remove("retry.bin")) return 9;
  if(setjmp(env)==0){
    libis_file_can_read("%02048d",1);
    return 2;
  }
  if(libis_set_error_handler(prior)!=caught) return 10;
  return libis_file_can_read("%s","missing-libis-test-file");
}
