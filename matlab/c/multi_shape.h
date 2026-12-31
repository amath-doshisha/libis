/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_MULTI_SHAPE_H
#define LIBIS_MULTI_SHAPE_H

/** Validate and expand borrowed dimensions before allocating the constant. */
static mxArray *make_constant(int n,const mxArray **v,void (*init)(array *))
{
  int *dim=NULL;
  int rank=validate_shape(n,v,&dim);
  char type=(char)mxGetChars(v[0])[0];
  if(init==libis_array_set_eye && (rank!=2 || !strchr("rcRC",type)))
    MATLAB_ERROR("Expected a two-dimensional multi identity matrix.");
  array *x=own_array(2,libis_array_allocate(type,rank,dim));
  mxFree(dim);
  init(x);
  if(init==libis_array_set_inf || init==libis_array_set_nan){
    for(int i=0;i<ARRAY_SIZE(x);++i){
      if(type=='z') Z_I(ARRAY_ZVEC(x,i))=0;
      if(type=='c') mpfr_set_zero(C_I(ARRAY_CVEC(x,i)),1);
    }
  }
  return array_to_mxArray(x);
}
#endif
