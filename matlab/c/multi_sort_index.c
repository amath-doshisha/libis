/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Borrow a component without changing its precision or the comparison mode. */
static rmulti *sort_key(array *x,array *mag,array *phase,int k,size_t i)
{
  if(mag) return ARRAY_RVEC((k?phase:mag),i);
  if(ARRAY_TYPE(x)=='r') return ARRAY_RVEC(x,i);
  if(ARRAY_TYPE(x)=='R') return k?ARRAY_RVEC1(x,i):ARRAY_RVEC0(x,i);
  int interval=ARRAY_TYPE(x)=='C';
  cmulti *z=interval && (k%2)?ARRAY_CVEC1(x,i):ARRAY_CVEC0(x,i);
  return k>=1+interval?C_I(z):C_R(z);
}

/** Stable local indices along a MATLAB dimension, with missing placement
 * independent of direction. Borrow x and order real/imaginary components
 * (lower then upper for intervals), or magnitude then angle for points.
 * Inputs: record, dimension, descending, missing-first, polar, angle precision.
 * Flags are double 0/1. Reject empty records and invalid dimensions.
 * Slot 0 owns x, 2 angles, 3 magnitudes and 4 the original missing mask.
 * The caller gathers unchanged records using the one-based double result.
 */
static void multi_sort_index(int nlhs,mxArray **plhs,int nrhs,const mxArray **prhs)
{
  const mxArray **v=prhs+N0;
  size_t count=mxGetNumberOfElements(v[0]);
  (void)nlhs;
  (void)nrhs;
  if(!mxIsStruct(v[0]) || !count || count>SIZE_MAX/(2*sizeof(size_t)))
    MATLAB_ERROR("Expected nonempty sort records.");
  for(int k=1;k<=5;k++){
    if(!mxIsDouble(v[k]) || mxIsComplex(v[k]) || mxGetNumberOfElements(v[k])!=1)
      MATLAB_ERROR("Expected real scalar sort arguments.");
    double f=mxGetScalar(v[k]);
    if(k>=2 && k<=4 && f!=0 && f!=1) MATLAB_ERROR("Invalid sort flag.");
  }
  double dim=mxGetScalar(v[1]),prec=mxGetScalar(v[5]);
  int desc=(int)mxGetScalar(v[2]),first=(int)mxGetScalar(v[3]),polar=(int)mxGetScalar(v[4]);
  if(!(dim>=1 && dim<=mxGetNumberOfDimensions(v[0])) || dim!=floor(dim) ||
     !(prec>=MPFR_PREC_MIN && prec<=INT_MAX && prec<=(double)MPFR_PREC_MAX) || prec!=floor(prec))
    MATLAB_ERROR("Invalid sort dimension or precision.");
  const mwSize *dims=mxGetDimensions(v[0]);
  size_t n=dims[(size_t)dim-1],stride=1;
  for(size_t k=0;k<(size_t)dim-1;k++) stride*=dims[k];
  plhs[0]=mxCreateNumericArray(mxGetNumberOfDimensions(v[0]),dims,mxDOUBLE_CLASS,mxREAL);
  double *out=GET_DOUBLE(plhs[0]);
  size_t *work=mxMalloc(2*n*sizeof *work);
  array *x=mxArray_to_array(v[0],0);
  char type=ARRAY_TYPE(x);
  if(polar && (type=='R' || type=='C')) MATLAB_ERROR("Intervals require endpoint order.");
  array *mask=own_array(4,libis_array_isnan(x));
  int *missing=ARRAY_P0_I(mask);
  array *mag=NULL,*phase=NULL;
  int keys=type=='C'?4:(type=='r' && !polar?1:2);
  if(polar){
    mag=own_array(3,libis_array_abs(x));
    if(prec>libis_get_default_prec()) libis_set_default_prec((int)prec);
    phase=point_angles(x);
  }
  for(size_t column=0;column<count/n;column++){
    size_t base=(column/stride)*stride*n+column%stride;
    size_t *src=work,*dst=work+n;
    for(size_t j=0;j<n;j++) src[j]=base+j*stride;
    for(size_t width=1;width<n;width*=2){
      for(size_t start=0;start<n;start+=2*width){
        size_t mid=start+width<n?start+width:n;
        size_t end=mid+width<n?mid+width:n;
        size_t l=start,r=mid;
        for(size_t j=start;j<end;j++){
          int right=l==mid;
          if(!right && r<end){
            size_t a=src[l],b=src[r];
            if(missing[a]!=missing[b]) right=missing[b]==first;
            else if(!missing[a]){
              for(int k=0;k<keys;k++){
                int cmp=mpfr_cmp(sort_key(x,mag,phase,k,a),sort_key(x,mag,phase,k,b));
                if(cmp){ right=desc?cmp<0:cmp>0; break; }
              }
            }
          }
          dst[j]=right?src[r++]:src[l++];
        }
      }
      size_t *swap=src;src=dst;dst=swap;
    }
    for(size_t j=0;j<n;j++) out[base+j*stride]=(double)((src[j]-base)/stride+1);
  }
  mxFree(work);
}
