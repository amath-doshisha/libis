/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<math.h>
#include<isys.h>

int main(int argc, const char *argv[])
{
  int i,k,l;
  int status=EXIT_FAILURE;
  char x_type='r',y_type='r';
  int x_ndim=3,x_dim[]={2,1,2,1,2};
  int y_ndim=3,y_dim[]={1,2,1,2,1};
  array *x=NULL,*y=NULL,*z=NULL;

  for(i=1; i<argc; i+=2){
    if(STR_EQ(argv[i],"-h")) return 0;
    if(i+1>=argc) return 2;
    const char *arg=argv[i+1];
    if(STR_EQ(argv[i],"-x-type") || STR_EQ(argv[i],"-y-type")){
      if(strlen(arg)!=1 || !strchr("dzrcRC",arg[0])) return 2;
      if(argv[i][1]=='x') x_type=arg[0]; else y_type=arg[0];
    }else if(STR_EQ(argv[i],"-x-ndim") || STR_EQ(argv[i],"-y-ndim")){
      if(strlen(arg)!=1 || *arg<'1' || *arg>'5') return 2;
      if(argv[i][1]=='x') x_ndim=*arg-'0'; else y_ndim=*arg-'0';
    }else return 2;
  }

  x=libis_array_allocate(x_type,x_ndim,x_dim);
  if(x==NULL){
    fprintf(stderr,"test_array: array_allocate returned NULL for x.\n");
    goto cleanup;
  }
  y=libis_array_allocate(y_type,y_ndim,y_dim);
  if(y==NULL){
    fprintf(stderr,"test_array: array_allocate returned NULL for y.\n");
    goto cleanup;
  }
  
  //  libis_init_genrand(0);
  //  libis_array_set_rand(x,-1000,1000);
  //  libis_array_set_rand(y,-1000,1000);
  
  libis_array_set_grid(x);
  libis_array_set_grid(y);
  //  z=libis_array_add(x,y);
  //  z=libis_array_sub(x,y);
  z=libis_array_mul(x,y);
  if(z==NULL){
    fprintf(stderr,"test_array: libis_array_mul returned NULL for x(");
    for(i=0; i<x_ndim; i++){ fprintf(stderr,"%s%d",i?"x":"",x_dim[i]); }
    fprintf(stderr,") and y(");
    for(i=0; i<y_ndim; i++){ fprintf(stderr,"%s%d",i?"x":"",y_dim[i]); }
    fprintf(stderr,").\n");
    goto cleanup;
  }
  //  z=libis_array_div(x,y);


  printf("---\n");
  printf("type(x)='%c'\n",ARRAY_TYPE(x));
  libis_array_print(x,"x",'g',3);
  printf("---\n");
  printf("type(y)='%c'\n",ARRAY_TYPE(y));
  libis_array_print(y,"y",'g',3);
  printf("---\n");
  printf("type(z)='%c'\n",ARRAY_TYPE(z));
  libis_array_print(z,"z",'g',3);
  printf("---\n");


  printf("size(x)="); libis_ivec_put(ARRAY_NDIM(x),ARRAY_DIM_P(x),"x"); printf("\n");
  printf("size(y)="); libis_ivec_put(ARRAY_NDIM(y),ARRAY_DIM_P(y),"x"); printf("\n");
  printf("size(z)="); libis_ivec_put(ARRAY_NDIM(z),ARRAY_DIM_P(z),"x"); printf("\n");

  if(libis_array_same_dim_check(x,y)){ printf("dim(x)=dim(y)\n"); }else{ printf("dim(x)!=dim(y)\n"); }
  k=libis_array_get_subdim(x,y);
  l=libis_array_get_subdim(y,x);
       if(k>0){ printf("dim(x)<dim(y), k=%d\n",k); }
  else if(l>0){ printf("dim(x)>dim(y), l=%d\n",l); }
  else        { printf("dim(x)<>dim(y)\n"); }
  printf("compatible(x,y)=%d\n",libis_array_compatible_dim_check(x,y));
  

  status=EXIT_SUCCESS;
cleanup:
  x=libis_array_free(x);
  y=libis_array_free(y);
  z=libis_array_free(z);


  /*
  int s_digits=3,digits=6,i,x_type='d',y_type='m',z_type='s',ndim=2,dim[]={5,3,2,2,3},adim[]={3,3};
  char f='f',mode[]="          ";
  array *x=NULL,*y=NULL,*z=NULL,*a=NULL;

  // options
  for(i=0; i<argc; i++){
    if(STR_EQ(argv[i],"-ndim") && i+1<argc){ ndim=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-zeros")){ strcpy(mode,"zeros"); }
    else if(STR_EQ(argv[i],"-ones")){ strcpy(mode,"ones"); }
    else if(STR_EQ(argv[i],"-nan")){ strcpy(mode,"nan"); }
    else if(STR_EQ(argv[i],"-inf")){ strcpy(mode,"inf"); }
    else if(STR_EQ(argv[i],"-grid")){ strcpy(mode,"grid"); }
    else if(STR_EQ(argv[i],"-rand")){ strcpy(mode,"rand"); }
    else if(STR_EQ(argv[i],"-x-s")){ x_type='s'; }
    else if(STR_EQ(argv[i],"-x-i")){ x_type='i'; }
    else if(STR_EQ(argv[i],"-x-d")){ x_type='d'; }
    else if(STR_EQ(argv[i],"-x-z")){ x_type='z'; }
    else if(STR_EQ(argv[i],"-x-r")){ x_type='r'; }
    else if(STR_EQ(argv[i],"-x-c")){ x_type='c'; }
    else if(STR_EQ(argv[i],"-x-R")){ x_type='R'; }
    else if(STR_EQ(argv[i],"-x-C")){ x_type='C'; }
    else if(STR_EQ(argv[i],"-y-copy"))  { y_type='a'; }
    else if(STR_EQ(argv[i],"-y-clone")) { y_type='b'; }
    else if(STR_EQ(argv[i],"-y-char"))  { y_type='c'; }
    else if(STR_EQ(argv[i],"-y-int"))   { y_type='i'; }
    else if(STR_EQ(argv[i],"-y-double")){ y_type='d'; }
    else if(STR_EQ(argv[i],"-y-multi")) { y_type='m'; }
    else if(STR_EQ(argv[i],"-y-imulti")){ y_type='I'; }
    else if(STR_EQ(argv[i],"-y-real"))  { y_type='r'; }
    else if(STR_EQ(argv[i],"-y-complex")){ y_type='C'; }   
    else if(STR_EQ(argv[i],"-z-copy"))  { z_type='a'; }
    else if(STR_EQ(argv[i],"-z-clone")) { z_type='b'; }
    else if(STR_EQ(argv[i],"-z-char"))  { z_type='c'; }
    else if(STR_EQ(argv[i],"-z-int"))   { z_type='i'; }
    else if(STR_EQ(argv[i],"-z-double")){ z_type='d'; }
    else if(STR_EQ(argv[i],"-z-multi")) { z_type='m'; }
    else if(STR_EQ(argv[i],"-z-imulti")){ z_type='I'; }
    else if(STR_EQ(argv[i],"-z-real"))  { z_type='r'; }
    else if(STR_EQ(argv[i],"-z-complex")){ z_type='C'; }
    else if(STR_EQ(argv[i],"-char-digits") && i+1<argc){ s_digits=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-digits") && i+1<argc){ digits=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-f")){ f='f'; }
    else if(STR_EQ(argv[i],"-e")){ f='e'; }
    else if(STR_EQ(argv[i],"-g")){ f='g'; }
  }

  // allocate of x
  x=libis_array_allocate(x_type,ndim,dim);
  libis_init_genrand(0);
  libis_array_set_rand(x,-1000,1000);

  // init of x
  if(STR_EQ(mode,"zeros")){ libis_array_set_zeros(x); }
  else if(STR_EQ(mode,"ones")){ libis_array_set_ones(x); }
  else if(STR_EQ(mode,"nan")){ libis_array_set_nan(x); }
  else if(STR_EQ(mode,"inf")){ libis_array_set_inf(x); }
  else if(STR_EQ(mode,"inf")){ libis_array_set_all_d(x,-M_PI); }
  else if(STR_EQ(mode,"rand")){ libis_init_genrand(0); libis_array_set_rand(x,-1000,1000); }
  else if(STR_EQ(mode,"grid")){ libis_array_set_grid(x); }
  
  // output of x
  printf("type(x)=%c\n",ARRAY_TYPE(x));
  printf("size(x)=["); libis_ivec_put(ARRAY_NDIM(x),ARRAY_DIM_P(x),","); printf("]\n");
  libis_array_print(x,"x",f,digits);
  //  libis_array_put(x);

  printf("==============\n");
  
  // y=func(x)
       if(y_type=='c'){ printf("y=char(x)\n");    y=libis_array_get_char   (x,f,s_digits); }
  else if(y_type=='a'){ printf("y=round(x)\n");   y=libis_array_copy       (x); }
  else if(y_type=='b'){ printf("y=x\n");          y=libis_array_clone      (x); }
  else if(y_type=='i'){ printf("y=int(x)\n");     y=libis_array_get_int    (x); }
  else if(y_type=='d'){ printf("y=double(x)\n");  y=libis_array_get_double (x); }
  else if(y_type=='m'){ printf("y=multi(x)\n");   y=libis_array_get_multi  (x); }
  else if(y_type=='I'){ printf("y=imulti(x)\n");  y=libis_array_get_imulti (x); }
  else if(y_type=='r'){ printf("y=real(x)\n");    y=libis_array_get_real   (x); }
  else if(y_type=='C'){ printf("y=complex(x)\n"); y=libis_array_get_complex(x); }
  else{ y=libis_array_clone(x); }

  // output of y
  if(y!=NULL){
    printf("type(y)=%c\n",ARRAY_TYPE(y));
    printf("size(y)=["); libis_ivec_put(ARRAY_NDIM(y),ARRAY_DIM_P(y),","); printf("]\n");
    libis_array_print(y,"y",f,digits);
    //  libis_array_put(y);
  }else{
    printf("y=NULL\n");
  }
  
  printf("==============\n");
  
  // z=func(y)
       if(z_type=='c'){ printf("z=char(y)\n");    z=libis_array_get_char   (y,f,s_digits); }
  else if(z_type=='a'){ printf("z=round(y)\n");   z=libis_array_copy       (y); }
  else if(z_type=='b'){ printf("z=y\n");          z=libis_array_clone      (y); }
  else if(z_type=='i'){ printf("z=int(y)\n");     z=libis_array_get_int    (y); }
  else if(z_type=='d'){ printf("z=double(y)\n");  z=libis_array_get_double (y); }
  else if(z_type=='m'){ printf("z=multi(y)\n");   z=libis_array_get_multi  (y); }
  else if(z_type=='I'){ printf("z=imulti(y)\n");  z=libis_array_get_imulti (y); }
  else if(z_type=='r'){ printf("z=real(y)\n");    z=libis_array_get_real   (y); }
  else if(z_type=='C'){ printf("z=complex(y)\n"); z=libis_array_get_complex(y); }
  else                { printf("z=y\n");          z=libis_array_clone      (y); }

  // output of y
  if(z!=NULL){    
    printf("type(z)=%c\n",ARRAY_TYPE(z));
    printf("size(z)=["); libis_ivec_put(ARRAY_NDIM(z),ARRAY_DIM_P(z),","); printf("]\n");
    libis_array_print(z,"z",f,digits);
    //  libis_array_put(z);
  }else{
    printf("z=NULL\n");
  }

  printf("==============\n");
  // allocate of a
  a=libis_array_allocate('a',1,adim);
  ARRAY_AVEC(a,0)=x;
  ARRAY_AVEC(a,1)=y;
  ARRAY_AVEC(a,2)=z;
  libis_array_put(a);
  libis_array_print(a,"a",f,digits);

  //  x=libis_array_free(x);
  //  y=libis_array_free(y);
  //  z=libis_array_free(z);
  a=libis_array_free(a);
  */
  
  return status;
}
