/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief multi型行列から複素数行列の生成 y=complex(x) or z=complex(x,y)
 */
void multi_complex(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL,*z=NULL;
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  if(nrhs-N0>=3){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxrhs","Too many input arguments."); }
  // Case: y=complex(x)
  if(nrhs-N0==1){
    // input
    x=mxArray_to_array(prhs[N0]);
    // y=get_complex(x)
    y=libis_array_get_complex(x);
    // error
    if(y==NULL){ MATLAB_ERROR("y=multi_complex(x): not supported type, or not supported size."); }
    // output
    plhs[0]=array_to_mxArray(y);
    x=libis_array_free(x);
    y=libis_array_free(y);
    return;
  }
  // Case: z=complex(x,y)
  if(nrhs-N0==2){
    // input
    x=mxArray_to_array(prhs[N0]);
    y=mxArray_to_array(prhs[N0+1]);
    // y=get_complex(x)
    z=libis_array_complex_from_parts(x,y);
    // error
    if(z==NULL){ MATLAB_ERROR("z=multi_complex(x,y): not supported type, or not supported size."); }
    // output
    plhs[0]=array_to_mxArray(z);
    x=libis_array_free(x);
    y=libis_array_free(y);
    z=libis_array_free(z);
  }
}

//EOF
