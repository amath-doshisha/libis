/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 検査済みの倍精度配列(d,z)、構造体(r,c,R,C)、文字配列を格納したセル配列(s)を変換する。確保直後に入力スロット（0または1）へ登録し、ゲートウェイで解放する。
 */

static array *read_operand(const mxArray *x,int slot,int selection)
{
  char type='r',*buf=NULL;
  int ndim,*dim=NULL,i;
  array *A=NULL;  
  int index[16];
  if(mxIsStruct(x)){
    /* validate_input checked the names. Each operand may order them differently. */
    int len;
    const char **fields=record_fields(x,&type,&len);
    int offset=0;
    /* -1 reads all parts, 0/1 select endpoints, 2/3 select real/imag.
     * Complex intervals store real and imaginary fields interleaved by bound. */
    if(selection>=2 && (type=='c' || type=='C')){
      len/=2;
      type=type=='C' ? 'R' : 'r';
      for(int j=0;j<len;j++)
        index[j]=mxGetFieldNumber(x,fields[8*(j/4)+4*(selection-2)+j%4]);
    }else{
      if(selection>=0 && selection<2 && (type=='R' || type=='C')){
        len/=2;
        offset=selection*len;
        type=type=='R' ? 'r' : 'c';
      }
      for(int j=0;j<len;j++) index[j]=mxGetFieldNumber(x,fields[offset+j]);
    }
  }else if(mxIsDouble(x)){
    if(mxIsComplex(x)){ type='z'; }
    else              { type='d'; }
  }else if(mxIsCell(x)){
    type='s';
  }else{ MATLAB_ERROR("mxArray_to_array: Unsupported type.");}
  // get size
  ndim=mxGetNumberOfDimensions(x);
  dim=mxMalloc((size_t)ndim*sizeof *dim);
  for(i=0; i<ndim; i++){ dim[i]=mxGetDimensions(x)[i]; }
  // allocate
  A=own_array(slot,libis_array_allocate(type,ndim,dim));
  mxFree(dim);
  /* Dense native arrays need no per-element MATLAB API calls. */
  if(!ARRAY_SIZE(A)) return A;
  if(type=='d'){
    memcpy(&ARRAY_DVEC(A,0),GET_DOUBLE(x),(size_t)ARRAY_SIZE(A)*sizeof(double));
    return A;
  }
  if(type=='z'){
#if MX_HAS_INTERLEAVED_COMPLEX
    const mxComplexDouble *z=mxGetComplexDoubles(x);
    for(i=0;i<ARRAY_SIZE(A);i++) Z_SET(ARRAY_ZVEC(A,i),z[i].real,z[i].imag);
#else
    const double *re=mxGetPr(x),*im=mxGetPi(x);
    for(i=0;i<ARRAY_SIZE(A);i++) Z_SET(ARRAY_ZVEC(A,i),re[i],im[i]);
#endif
    return A;
  }
  for(i=0; i<ARRAY_SIZE(A); i++){
    if(ARRAY_TYPE(A)=='r'){
      mxArray_to_rmulti(ARRAY_RVEC(A,i),x,i,index);
    }else if(ARRAY_TYPE(A)=='c'){
      mxArray_to_rmulti(C_R(ARRAY_CVEC(A,i)),x,i,index);
      mxArray_to_rmulti(C_I(ARRAY_CVEC(A,i)),x,i,index+4);
    }else if(ARRAY_TYPE(A)=='R'){
      mxArray_to_rmulti(ARRAY_RVEC0(A,i),x,i,index);
      mxArray_to_rmulti(ARRAY_RVEC1(A,i),x,i,index+4);
    }else if(ARRAY_TYPE(A)=='C'){
      mxArray_to_rmulti(C_R(ARRAY_CVEC0(A,i)),x,i,index);
      mxArray_to_rmulti(C_I(ARRAY_CVEC0(A,i)),x,i,index+4);
      mxArray_to_rmulti(C_R(ARRAY_CVEC1(A,i)),x,i,index+8);
      mxArray_to_rmulti(C_I(ARRAY_CVEC1(A,i)),x,i,index+12);
    }else if(ARRAY_TYPE(A)=='s'){
      if(mxGetCell(x,i)!=NULL && mxIsChar(mxGetCell(x,i))){
	buf=mxArrayToString(mxGetCell(x,i));
	ARRAY_SVEC(A,i)=libis_char_new(buf,NULL);
	mxFree(buf); buf=NULL;
      }else{ MATLAB_ERROR("mxArray_to_array: The entries of cell should be Char."); }
    }
    else{ MATLAB_ERROR("mxArray_to_array: Unsupported type.");}
  }
  return A;
}

/** Convert all components. Endpoint selection is reserved for imulti0/1. */
array *mxArray_to_array(const mxArray *x,int slot)
{
  return read_operand(x,slot,-1);
}
