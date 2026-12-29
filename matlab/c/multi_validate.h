/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/* The MATLAB layout stores one native limb per uint64 element. */
_Static_assert(sizeof(mpfr_prec_t)<=sizeof(int64_t) &&
               sizeof(mpfr_exp_t)<=sizeof(int64_t) &&
               sizeof(mpfr_sign_t)<=sizeof(int32_t) && GMP_NUMB_BITS<=64,
               "MPFR fields exceed the MATLAB multi layout");

/* Validate the legacy MPFR structure before allocating library objects. */
static void validate_part(const mxArray *x, mwIndex i, const char **names)
{
  const mxClassID classes[]={mxINT64_CLASS,mxINT32_CLASS,mxINT64_CLASS,mxUINT64_CLASS};
  const mxArray *v[4];
  for(int j=0;j<4;j++){
    v[j]=mxGetField(x,i,names[j]);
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
  if(exp==__MPFR_EXP_NAN || exp==__MPFR_EXP_INF || exp==__MPFR_EXP_ZERO) return;
  if(exp<mpfr_get_emin_min() || exp>mpfr_get_emax_max()) MATLAB_ERROR("Invalid exponent.");
  const uint64_t *digits=(const uint64_t*)mxGetData(v[3]);
  unsigned pad=GMP_NUMB_BITS-1-(unsigned)((prec-1)%GMP_NUMB_BITS);
  if(!(digits[n-1] & (UINT64_C(1)<<(GMP_NUMB_BITS-1))) ||
     (digits[0] & ((UINT64_C(1)<<pad)-1))) MATLAB_ERROR("Invalid significand.");
#if GMP_NUMB_BITS < 64
  for(mwIndex j=0;j<n;j++) if(digits[j]>GMP_NUMB_MASK) MATLAB_ERROR("Invalid limb.");
#endif
}

static void check_product(mwSize *count, double value)
{
  if(!isfinite(value) || value<0 || value>INT_MAX || floor(value)!=value ||
     (value>0 && *count>INT_MAX/(mwSize)value)) MATLAB_ERROR("Invalid dimension.");
  *count*=(mwSize)value;
}

static void validate_input(const mxArray *x)
{
  if(mxIsSparse(x) || mxGetNumberOfDimensions(x)>INT_MAX) MATLAB_ERROR("Invalid array.");
  mwSize count=1;
  for(mwIndex k=0;k<mxGetNumberOfDimensions(x);k++) check_product(&count,mxGetDimensions(x)[k]);
  if(mxIsCell(x)){
    for(mwIndex i=0;i<count;i++)
      if(!mxGetCell(x,i) || !mxIsChar(mxGetCell(x,i))) MATLAB_ERROR("Expected a cell of text.");
  }
  if(!mxIsStruct(x)) return;
  const char *first=mxGetFieldNameByNumber(x,0);
  const char **fields=NULL;
  int len=0;
  if(first && STR_EQ(first,r_field_names[0])){fields=r_field_names;len=4;}
  if(first && STR_EQ(first,c_field_names[0])){fields=c_field_names;len=8;}
  if(first && STR_EQ(first,R_field_names[0])){fields=R_field_names;len=8;}
  if(first && STR_EQ(first,C_field_names[0])){fields=C_field_names;len=16;}
  if(!fields || mxGetNumberOfFields(x)!=len) MATLAB_ERROR("Unknown multi layout.");
  for(mwIndex i=0;i<count;i++)
    for(int j=0;j<len;j+=4) validate_part(x,i,fields+j);
}

static void validate_shape(int n,const mxArray **v)
{
  if(n<2 || !mxIsChar(v[0]) || mxGetNumberOfElements(v[0])!=1 ||
     !mxGetChars(v[0])[0] || mxGetChars(v[0])[0]>127 ||
     !strchr("idzrcRC",mxGetChars(v[0])[0])) MATLAB_ERROR("Invalid array type.");
  mwSize count=1;
  for(int i=1;i<n;i++){
    if(!mxIsDouble(v[i]) || mxIsComplex(v[i]) || mxIsEmpty(v[i]) ||
       mxGetM(v[i])!=1 || (n>2 && mxGetNumberOfElements(v[i])!=1)) MATLAB_ERROR("Invalid size.");
    for(mwIndex j=0;j<mxGetNumberOfElements(v[i]);j++) check_product(&count,GET_DOUBLE(v[i])[j]);
  }
  if(n==2 && mxGetNumberOfElements(v[1])==1) check_product(&count,mxGetScalar(v[1]));
}
