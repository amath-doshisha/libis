/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_MULTI_VALIDATE_H
#define LIBIS_MULTI_VALIDATE_H
/* The MATLAB layout stores one native limb per uint64 element. */
_Static_assert(sizeof(mpfr_prec_t)<=sizeof(int64_t) &&
               sizeof(mpfr_exp_t)<=sizeof(int64_t) &&
               sizeof(mpfr_sign_t)<=sizeof(int32_t) && GMP_NUMB_BITS<=64,
               "MPFR fields exceed the MATLAB multi layout");

/** Check one MPFR component at index i. Specials skip regular exponent and limb-content checks. */
static int validate_part(const mxArray *x, mwIndex i, const int *index)
{
  const mxClassID classes[]={mxINT64_CLASS,mxINT32_CLASS,mxINT64_CLASS,mxUINT64_CLASS};
  const mxArray *v[4];
  for(int j=0;j<4;j++){
    v[j]=mxGetFieldByNumber(x,i,index[j]);
    if(!v[j] || mxGetClassID(v[j])!=classes[j] || mxIsSparse(v[j]) ||
       mxIsComplex(v[j]) || (j<3 && mxGetNumberOfElements(v[j])!=1))
      MATLAB_ERROR("Invalid multi field.");
  }
  int64_t prec=*(int64_t*)mxGetData(v[0]), exp=*(int64_t*)mxGetData(v[2]);
  int32_t sign=*(int32_t*)mxGetData(v[1]);
  if(prec<MPFR_PREC_MIN || prec>INT_MAX || prec>MPFR_PREC_MAX || (sign!=1 && sign!=-1))
    MATLAB_ERROR("Invalid precision or sign.");
  mwSize n=(mwSize)((prec-1)/GMP_NUMB_BITS+1);
  if(mxGetNumberOfElements(v[3])!=n) MATLAB_ERROR("Invalid significand length.");
  if(exp==__MPFR_EXP_NAN || exp==__MPFR_EXP_INF || exp==__MPFR_EXP_ZERO) return (int)prec;
  /* Regular input records must fit both the active MPFR range and
   * the signed exponent returned by get_exp. Specials were handled above. */
  if(exp<mpfr_get_emin() || exp>mpfr_get_emax() || exp<INT_MIN || exp>INT_MAX)
    MATLAB_ERROR("Exponent outside the active range.");
  const uint64_t *digits=(const uint64_t*)mxGetData(v[3]);
  unsigned pad=GMP_NUMB_BITS-1-(unsigned)((prec-1)%GMP_NUMB_BITS);
  if(!(digits[n-1] & (UINT64_C(1)<<(GMP_NUMB_BITS-1))) ||
     (digits[0] & ((UINT64_C(1)<<pad)-1))) MATLAB_ERROR("Invalid significand.");
#if GMP_NUMB_BITS < 64
  for(mwIndex j=0;j<n;j++) if(digits[j]>GMP_NUMB_MASK) MATLAB_ERROR("Invalid limb.");
#endif
  return (int)prec;
}

/** Multiply *count by a nonnegative integer dimension after checking both against INT_MAX. */
static void check_product(mwSize *count, double value)
{
  if(!isfinite(value) || value<0 || value>INT_MAX || floor(value)!=value ||
     (value>0 && *count>INT_MAX/(mwSize)value)) MATLAB_ERROR("Invalid dimension.");
  *count*=(mwSize)value;
}

/** Resolve a record by its leading field. Other fields may be permuted. */
static const char **record_fields(const mxArray *x,char *type,int *len)
{
  const char *first=mxGetFieldNameByNumber(x,0);
  if(first){
    if(STR_EQ(first,r_field_names[0])){ *type='r'; *len=4; return r_field_names; }
    if(STR_EQ(first,c_field_names[0])){ *type='c'; *len=8; return c_field_names; }
    if(STR_EQ(first,R_field_names[0])){ *type='R'; *len=8; return R_field_names; }
    if(STR_EQ(first,C_field_names[0])){ *type='C'; *len=16; return C_field_names; }
  }
  MATLAB_ERROR("Unknown multi layout.");
  return NULL;
}

/** Check dense dimensions, cell text and r/c/R/C record layout, including empty layouts. Does not compare interval endpoints. */
static int validate_input(const mxArray *x)
{
  if(mxIsSparse(x) || mxGetNumberOfDimensions(x)>INT_MAX ||
     mxGetNumberOfDimensions(x)>SIZE_MAX/sizeof(int)) MATLAB_ERROR("Invalid array.");
  mwSize count=1;
  for(mwIndex k=0;k<mxGetNumberOfDimensions(x);k++) check_product(&count,mxGetDimensions(x)[k]);
  if(mxIsCell(x)){
    for(mwIndex i=0;i<count;i++)
      if(!mxGetCell(x,i) || !mxIsChar(mxGetCell(x,i))) MATLAB_ERROR("Expected a cell of text.");
  }
  if(!mxIsStruct(x)) return 0;
  if(!mxGetNumberOfFields(x)) MATLAB_ERROR("Missing multi fields.");
  char type;
  int len;
  const char **fields=record_fields(x,&type,&len);
  if(mxGetNumberOfFields(x)!=len) MATLAB_ERROR("Unknown multi layout.");
  /* Empty records still carry the full layout. */
  int index[16];
  for(int j=0;j<len;j++){
    index[j]=mxGetFieldNumber(x,fields[j]);
    if(index[j]<0) MATLAB_ERROR("Missing multi field.");
  }
  int best=0;
  for(mwIndex i=0;i<count;i++){
    for(int j=0;j<len;j+=4){
      int precision=validate_part(x,i,index+j);
      if(precision>best) best=precision;
    }
  }
  return best;
}

/** Check type (i,d,z,r,c,R,C) then sizes: one square order, a row of sizes or separate scalars. */
static int validate_shape(int n,const mxArray **v,int **dim)
{
  if(n<2 || !mxIsChar(v[0]) || mxGetNumberOfElements(v[0])!=1 ||
     !mxGetChars(v[0])[0] || mxGetChars(v[0])[0]>127 ||
     !strchr("idzrcRC",mxGetChars(v[0])[0])) MATLAB_ERROR("Invalid array type.");
  mwSize count=1;
  mwSize length=n==2?mxGetNumberOfElements(v[1]):(mwSize)(n-1);
  if(length>INT_MAX || length>SIZE_MAX/sizeof(int)) MATLAB_ERROR("Invalid size.");
  int rank=length<2?2:(int)length;
  /* MATLAB reclaims this temporary if validation raises an error. */
  *dim=mxMalloc(sizeof(int)*(size_t)rank);
  int k=0;
  for(int i=1;i<n;i++){
    if(!mxIsDouble(v[i]) || mxIsComplex(v[i]) || mxIsEmpty(v[i]) ||
       mxGetM(v[i])!=1 || (n>2 && mxGetNumberOfElements(v[i])!=1) ||
       (n==2 && length>1 && !IS_ROW(n,v,i))) MATLAB_ERROR("Invalid size.");
    for(mwIndex j=0;j<mxGetNumberOfElements(v[i]);j++){
      double value=GET_DOUBLE(v[i])[j];
      check_product(&count,value);
      (*dim)[k++]=(int)value;
    }
  }
  if(k==1){
    check_product(&count,(*dim)[0]);
    (*dim)[1]=(*dim)[0];
  }
  return rank;
}

/** Dimensions only. Point restrictions and output counts belong to the command. */
static int is_square_record(const mxArray *x)
{
  return mxIsStruct(x) && !mxIsEmpty(x) && mxGetNumberOfDimensions(x)==2 &&
         mxGetM(x)==mxGetN(x);
}

/* The gateway has already validated the complete record layout. */
static int is_record_mode(int nrhs,const mxArray *prhs[])
{
  return mxIsStruct(prhs[N0]) && !mxIsEmpty(prhs[N0]) && IS_NUMR(nrhs,prhs,N0+1);
}

/** Both operands must be nonempty validated records. Shape and mode range are command-specific. */
static int is_record_pair(int nrhs,const mxArray *prhs[])
{
  return mxIsStruct(prhs[N0]) && mxIsStruct(prhs[N0+1]) &&
         !mxIsEmpty(prhs[N0]) && !mxIsEmpty(prhs[N0+1]) && IS_NUMR(nrhs,prhs,N0+2);
}

static int is_axis_matrix(const mxArray *v)
{
  return mxIsStruct(v) && !mxIsEmpty(v) && mxGetNumberOfDimensions(v)==2;
}
#endif
