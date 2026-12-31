/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_MULTI_APPLY_H
#define LIBIS_MULTI_APPLY_H

/* Like the numeric snapshot, these slots belong to the current gateway call.
 * Kernels borrow inputs and return a distinct owned result or NULL. */
/* Two inputs and up to five result/work arrays for eig_verify. */
enum { OPERAND_COUNT=7 };
static array *operands[OPERAND_COUNT];

/** Track a completed conversion or allocation until success or gateway failure. */
static array *own_array(int slot,array *value)
{
  operands[slot]=value;
  return value;
}

static void release_operands(void)
{
  for(int i=0;i<OPERAND_COUNT;i++){
    array *owned=operands[i];
    operands[i]=NULL;
    if(owned) libis_array_free(owned);
  }
}

static mxArray *finish_operation(array *result,const char *message)
{
  if(!result) MATLAB_ERROR(message);
  own_array(2,result);
  return array_to_mxArray(result);
}

/** Test all validated component exponents without reconstructing MPFR values.
 * mode 0 requires all finite, 1 and 2 detect any infinity or NaN respectively.
 * Mode 3 returns one logical for the entire interval array.
 * The gateway has already checked every field, including unused components.
 */
static mxArray *record_predicate(const mxArray *x,int mode)
{
  char type;
  int len;
  const char **fields=record_fields(x,&type,&len);
  int parts=len/4, index[4];
  for(int j=0;j<parts;j++) index[j]=mxGetFieldNumber(x,fields[4*j+2]);
  if(mode==3){
    if(type!='R' && type!='C') MATLAB_ERROR("Expected interval records.");
    for(mwIndex i=0;i<mxGetNumberOfElements(x);i++){
      for(int j=0;j<parts;j++){
        const mxArray *v=mxGetFieldByNumber(x,i,index[j]);
        int64_t e=*(const int64_t *)mxGetData(v);
        if(e==__MPFR_EXP_INF || e==__MPFR_EXP_NAN) return mxCreateLogicalScalar(0);
      }
    }
    return mxCreateLogicalScalar(1);
  }
  mxArray *result=mxCreateNumericArray(mxGetNumberOfDimensions(x),mxGetDimensions(x),mxINT32_CLASS,mxREAL);
  int32_t *out=mxGetData(result);
  mwSize count=mxGetNumberOfElements(x);
  for(mwIndex i=0;i<count;i++){
    int hit=0;
    for(int j=0;j<parts && !hit;j++){
      const mxArray *v=mxGetFieldByNumber(x,i,index[j]);
      int64_t e=*(const int64_t *)mxGetData(v);
      hit=(mode!=2 && e==__MPFR_EXP_INF) || (mode!=1 && e==__MPFR_EXP_NAN);
    }
    out[i]=mode ? hit : !hit;
  }
  return result;
}

/** The command table checks arity before dispatch. */
static mxArray *apply_unary(const mxArray **v,array *(*op)(array *),const char *message)
{
  mxArray_to_array(v[0],0);
  return finish_operation(op(operands[0]),message);
}

/** Decode only the requested complex component, then round to output precision. */
static mxArray *apply_component(const mxArray **v,int imaginary,const char *message)
{
  if(mxIsStruct(v[0])){
    const char *first=mxGetFieldNameByNumber(v[0],0);
    if(first && (first[0]=='c' || first[0]=='C')){
      array *part=read_operand(v[0],0,2+imaginary);
      return finish_operation(libis_array_real(part),message);
    }
  }
  return apply_unary(v,imaginary ? libis_array_imag : libis_array_real,message);
}

/** Keep the first conversion registered if the second raises an error. */
static mxArray *apply_binary(const mxArray **v,array *(*op)(array *,array *),const char *message)
{
  mxArray_to_array(v[0],0);
  mxArray_to_array(v[1],1);
  return finish_operation(op(operands[0],operands[1]),message);
}

/** Compare complex points by magnitude then argument until state restoration. */
static mxArray *apply_extreme(int n,const mxArray **v,int maximum)
{
  if(!mxIsStruct(v[0]))
    MATLAB_ERROR(maximum?"multi_max: The 1st-arg should be Struct.":"multi_min: The 1st-arg should be Struct.");
  libis_ccmp_set_abs_arg();
  libis_zcmp_set_abs_arg();
  if(n==1)
    return apply_unary(v,maximum?libis_array_max:libis_array_min,
        maximum?"z=multi_max(x): not supported type, or not supported size.":
                "z=multi_min(x): not supported type, or not supported size.");
  return apply_binary(v,maximum?libis_array_max2:libis_array_min2,
      maximum?"z=multi_max2(x,y): not supported type, or not supported size.":
              "z=multi_min2(x,y): not supported type, or not supported size.");
}
#endif
