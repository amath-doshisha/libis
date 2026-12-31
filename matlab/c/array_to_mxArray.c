/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief d,z は倍精度、i は int32、r,c,R,C は構造体配列として返す。次元数が非正なら 0×0 とする。
 */

mxArray *array_to_mxArray(array *A)
{
  mwSize ndim,*dim=NULL;
  mxArray *ret=NULL;
  int i;
  if(!A) MATLAB_ERROR("array_to_mxArray: Missing array.");
  ndim=ARRAY_NDIM(A)>0 ? (mwSize)ARRAY_NDIM(A) : 2;
  dim=mxCalloc(ndim,sizeof *dim);
  for(i=0;i<ARRAY_NDIM(A);i++) dim[i]=ARRAY_DIM(A,i);
  switch(ARRAY_TYPE(A)){
    case 'r': ret=mxCreateStructArray(ndim,dim,4,r_field_names); break;
    case 'c': ret=mxCreateStructArray(ndim,dim,8,c_field_names); break;
    case 'R': ret=mxCreateStructArray(ndim,dim,8,R_field_names); break;
    case 'C': ret=mxCreateStructArray(ndim,dim,16,C_field_names); break;
    case 'd': ret=mxCreateNumericArray(ndim,dim,mxDOUBLE_CLASS,mxREAL); break;
    case 'z': ret=mxCreateNumericArray(ndim,dim,mxDOUBLE_CLASS,mxCOMPLEX); break;
    case 'i': ret=mxCreateNumericArray(ndim,dim,mxINT32_CLASS,mxREAL); break;
    default: MATLAB_ERROR("array_to_mxArray: Unknown type.");
  }
  /* Component offsets below match the newly created layout above. */
  mxFree(dim);
  if(ARRAY_NDIM(A)<=0 || !ARRAY_SIZE(A)) return ret;
  if(ARRAY_TYPE(A)=='d'){
    memcpy(GET_DOUBLE(ret),&ARRAY_DVEC(A,0),(size_t)ARRAY_SIZE(A)*sizeof(double));
  }else if(ARRAY_TYPE(A)=='i'){
    int32_t *out=mxGetData(ret);
    for(i=0;i<ARRAY_SIZE(A);i++) out[i]=ARRAY_IVEC(A,i);
  }else if(ARRAY_TYPE(A)=='z'){
#if MX_HAS_INTERLEAVED_COMPLEX
    mxComplexDouble *z=mxGetComplexDoubles(ret);
    for(i=0;i<ARRAY_SIZE(A);i++){
      z[i].real=Z_R(ARRAY_ZVEC(A,i));
      z[i].imag=Z_I(ARRAY_ZVEC(A,i));
    }
#else
    double *re=mxGetPr(ret),*im=mxGetPi(ret);
    for(i=0;i<ARRAY_SIZE(A);i++){
      re[i]=Z_R(ARRAY_ZVEC(A,i));
      im[i]=Z_I(ARRAY_ZVEC(A,i));
    }
#endif
  }else{
    for(i=0; i<ARRAY_SIZE(A); i++){
      if(ARRAY_TYPE(A)=='r'){
	rmulti_to_mxArray(ret,i,ARRAY_RVEC(A,i),0);
      }else if(ARRAY_TYPE(A)=='c'){
	rmulti_to_mxArray(ret,i,C_R(ARRAY_CVEC(A,i)),0);
	rmulti_to_mxArray(ret,i,C_I(ARRAY_CVEC(A,i)),4);
      }else if(ARRAY_TYPE(A)=='R'){
	rmulti_to_mxArray(ret,i,ARRAY_RVEC0(A,i),0);
	rmulti_to_mxArray(ret,i,ARRAY_RVEC1(A,i),4);
      }else if(ARRAY_TYPE(A)=='C'){
	rmulti_to_mxArray(ret,i,C_R(ARRAY_CVEC0(A,i)),0);
	rmulti_to_mxArray(ret,i,C_I(ARRAY_CVEC0(A,i)),4);
	rmulti_to_mxArray(ret,i,C_R(ARRAY_CVEC1(A,i)),8);
	rmulti_to_mxArray(ret,i,C_I(ARRAY_CVEC1(A,i)),12);
      }else{
	MATLAB_ERROR("array_to_mxArray: Unknown type.");
      }
    }
  }

  return ret;
}

//EOF
