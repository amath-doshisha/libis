/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif
#if defined(__APPLE__) || defined(__linux__)
#include <dlfcn.h>
#elif defined(_WIN64)
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
/* Read the x64 import address slots, never a local linker thunk. */
extern void (*__imp___gmpz_init)(void);
extern void (*__imp_mpfr_get_version)(void);

#endif
#include "mex.h"
#include <stdint.h>
#include <limits.h>
#include <string.h>
#include <isys.h>

#define IS_DUBL(N,P,I)  ((N>I && mxIsDouble(P[I])))
#define IS_NUMR(N,P,I)  ((N>I && mxIsDouble(P[I]) && !mxIsComplex(P[I]) && mxGetNumberOfElements(P[I])==1))
#define IS_ROW(N,P,I)   ((N>I && mxIsDouble(P[I]) && mxGetM(P[I])==1 && mxGetN(P[I])>1 && (mxGetNumberOfDimensions(P[I])<=2 || (mxGetNumberOfDimensions(P[I])==3 && mxGetDimensions(P[I])[2]==1))))
#define IS_CHAR(N,P,I)  ((N>I && mxIsChar(P[I])))
#define IS_STRT(N,P,I)  ((N>I && mxIsStruct(P[I])))
#define IS_CELL(N,P,I)  ((N>I && mxIsCell(P[I])))
#define GET_DOUBLE(P)   ((double*)mxGetData(P))
static libis_error_handler saved_handler;
static int saved_prec;
static mpfr_rnd_t saved_mode;
static void restore_numeric_state(void){
  libis_set_error_handler(saved_handler);
  libis_set_default_prec(saved_prec);
  libis_set_round_mode(saved_mode);
}
static void gateway_failure(const char *function,int line){
  restore_numeric_state();
  mexErrMsgIdAndTxt("MATLAB:multi_mex:libis","libis error in %s at line %d",function,line);
}
static void multi_error(const char *id,const char *message){
  restore_numeric_state();
  mexErrMsgIdAndTxt(id,"%s",message);
}
#undef mexErrMsgIdAndTxt
#define mexErrMsgIdAndTxt(id,message) multi_error(id,message)
#define MATLAB_ERROR(S) multi_error("MATLAB:multi_mex",S)
#define MATLAB_WARN(S)  (mexWarnMsgIdAndTxt("MATLAB:multi_mex",S));
#define N0 3


/**
 * @brief Field names for the MATLAB numeric record.
 */
const char *r_field_names[]={"r_prec","r_sign","r_exp","r_digits"};  
const char *c_field_names[]=
  {"cr_prec","cr_sign","cr_exp","cr_digits",
  "ci_prec","ci_sign","ci_exp","ci_digits"};
const char *cr_field_names[]={"cr_prec","cr_sign","cr_exp","cr_digits"};
const char *ci_field_names[]={"ci_prec","ci_sign","ci_exp","ci_digits"};  
const char *R_field_names[]=
  {"R0_prec","R0_sign","R0_exp","R0_digits",
   "R1_prec","R1_sign","R1_exp","R1_digits"};
const char *R0_field_names[]={"R0_prec","R0_sign","R0_exp","R0_digits"};
const char *R1_field_names[]={"R1_prec","R1_sign","R1_exp","R1_digits"};
const char *C_field_names[]=
  {"C0r_prec","C0r_sign","C0r_exp","C0r_digits",
   "C0i_prec","C0i_sign","C0i_exp","C0i_digits",
   "C1r_prec","C1r_sign","C1r_exp","C1r_digits",
   "C1i_prec","C1i_sign","C1i_exp","C1i_digits"};
const char *C0r_field_names[]={"C0r_prec","C0r_sign","C0r_exp","C0r_digits"};
const char *C0i_field_names[]={"C0i_prec","C0i_sign","C0i_exp","C0i_digits"};
const char *C1r_field_names[]={"C1r_prec","C1r_sign","C1r_exp","C1r_digits"};
const char *C1i_field_names[]={"C1i_prec","C1i_sign","C1i_exp","C1i_digits"};

/**
 * functions
 */
#include "c/multi_validate.h"
#include"./c/mxArray_to_rmulti.c"
#include"./c/mxArray_to_array.c"
#include"./c/rmulti_to_mxArray.c"
#include"./c/array_to_mxArray.c"
#include"./c/multi_get_multi.c"
#include"./c/multi_get_imulti.c"
#include"./c/multi_get.c"
#include"./c/multi_get_d.c"
#include"./c/multi_get_s.c"
#include"./c/multi_get_prec.c"
#include"./c/multi_get_sign.c"
#include"./c/multi_get_exp.c"
#include"./c/multi_set_zeros.c"
#include"./c/multi_set_ones.c"
#include"./c/multi_set_nan.c"
#include"./c/multi_set_inf.c"
#include"./c/multi_set_eye.c"
#include"./c/multi_isnan.c"
#include"./c/multi_isinf.c"
#include"./c/multi_isfinite.c"
#include"./c/multi_eq.c"
#include"./c/multi_ne.c"
#include"./c/multi_ge.c"
#include"./c/multi_gt.c"
#include"./c/multi_le.c"
#include"./c/multi_lt.c"
#include"./c/multi_complex.c"
#include"./c/multi_real.c"
#include"./c/multi_imag.c"
#include"./c/multi_conj.c"
#include"./c/multi_abs.c"
#include "c/multi_angle.c"
#include "c/multi_eig_verify.c"
#include "c/multi_matgen_dhToda.c"
#include"./c/multi_floor.c"
#include"./c/multi_ceil.c"
#include"./c/multi_round.c"
#include"./c/multi_fix.c"
#include"./c/multi_fix2.c"
#include"./c/multi_fix10.c"
#include"./c/multi_uminus.c"
#include"./c/multi_sqrt.c"
#include"./c/multi_exp.c"
#include "./c/multi_elementary.c"
#include"./c/multi_log.c"
#include"./c/multi_log2.c"
#include"./c/multi_log10.c"
#include"./c/multi_plus.c"
#include"./c/multi_minus.c"
#include"./c/multi_times.c"
#include"./c/multi_rdivide.c"
#include"./c/multi_power.c"
#include"./c/multi_mtimes.c"
#include"./c/multi_mrdivide.c"
#include"./c/multi_mldivide.c"
#include"./c/multi_inv.c"
#include"./c/multi_eig.c"
#include"./c/multi_max.c"
#include"./c/multi_min.c"
#include"./c/multi_sum.c"
#include"./c/multi_imulti0.c"
#include"./c/multi_imulti1.c"
#include"./c/multi_imulti_mid.c"
#include"./c/multi_imulti_rad.c"
#include"./c/multi_imulti_mag.c"
#include"./c/multi_imulti_mig.c"

/* Counts exclude command, precision and rounding. Keep the command name
 * and its C handler together so that routing cannot silently drift. */
typedef struct {
  const char *name;
  int min_args, max_args, min_outputs, max_outputs;
  void (*call)(int,mxArray **,int,const mxArray **);
} multi_command;

#define COMMAND(name,lo,hi,first,last) {#name,lo,hi,first,last,multi_##name}
static const multi_command commands[]={
  COMMAND(eig_verify,1,3,1,4),
  COMMAND(matgen_dhToda,4,4,1,1),
  COMMAND(angle,1,1,0,1),
  COMMAND(get_multi,1,1,0,1),
  COMMAND(get_imulti,1,2,0,1),
  COMMAND(get,2,2,0,1),
  COMMAND(get_d,1,1,0,1),
  COMMAND(get_s,3,3,0,1),
  COMMAND(get_prec,1,1,0,1),
  COMMAND(get_sign,1,1,0,1),
  COMMAND(get_exp,1,1,0,1),
  COMMAND(set_zeros,2,INT_MAX,0,1),
  COMMAND(set_ones,2,INT_MAX,0,1),
  COMMAND(set_nan,2,INT_MAX,0,1),
  COMMAND(set_inf,2,INT_MAX,0,1),
  COMMAND(set_eye,2,3,0,1),
  COMMAND(isnan,1,1,0,1),
  COMMAND(isinf,1,1,0,1),
  COMMAND(isfinite,1,1,0,1),
  COMMAND(eq,2,2,0,1),
  COMMAND(ne,2,2,0,1),
  COMMAND(ge,2,2,0,1),
  COMMAND(gt,2,2,0,1),
  COMMAND(le,2,2,0,1),
  COMMAND(lt,2,2,0,1),
  COMMAND(complex,1,2,0,1),
  COMMAND(real,1,1,0,1),
  COMMAND(imag,1,1,0,1),
  COMMAND(conj,1,1,0,1),
  COMMAND(abs,1,1,0,1),
  COMMAND(floor,1,1,0,1),
  COMMAND(ceil,1,1,0,1),
  COMMAND(round,1,1,0,1),
  COMMAND(fix,1,1,0,1),
  COMMAND(fix2,2,2,0,1),
  COMMAND(fix10,2,2,0,1),
  COMMAND(uminus,1,1,0,1),
  COMMAND(sqrt,1,1,0,1),
  COMMAND(exp,1,1,0,1),
  COMMAND(elementary,2,2,0,1),
  COMMAND(log,1,1,0,1),
  COMMAND(log2,1,1,0,1),
  COMMAND(log10,1,1,0,1),
  COMMAND(plus,2,2,0,1),
  COMMAND(minus,2,2,0,1),
  COMMAND(times,2,2,0,1),
  COMMAND(rdivide,2,2,0,1),
  COMMAND(power,2,2,0,1),
  COMMAND(mtimes,2,2,0,1),
  COMMAND(mrdivide,2,2,0,1),
  COMMAND(mldivide,2,2,0,1),
  COMMAND(inv,1,1,0,1),
  COMMAND(eig,1,1,0,2),
  COMMAND(max,1,2,0,1),
  COMMAND(min,1,2,0,1),
  COMMAND(sum,1,1,0,1),
  COMMAND(imulti0,1,1,0,1),
  COMMAND(imulti1,1,1,0,1),
  /* Interval midpoint and radius, respectively. */
  COMMAND(imulti_mid,1,1,0,1),
  COMMAND(imulti_rad,1,1,0,1),
  COMMAND(imulti_mag,1,1,0,1),
  COMMAND(imulti_mig,1,1,0,1),
};
#undef COMMAND

static const multi_command *lookup_command(const char *name,int inputs,int outputs)
{
  for(size_t i=0;i<sizeof commands/sizeof commands[0];i++){
    const multi_command *entry=commands+i;
    if(!STR_EQ(name,entry->name)) continue;
    if(inputs<entry->min_args || inputs>entry->max_args)
      MATLAB_ERROR("Invalid input count.");
    if(outputs<entry->min_outputs || outputs>entry->max_outputs)
      MATLAB_ERROR("Invalid output count.");
    return entry;
  }
  MATLAB_ERROR("Unknown command.");
  return NULL;
}

/**
 * @brief mexFunction() for multi_mex
 */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
#if defined(__APPLE__) || defined(__linux__) || defined(_WIN64)
  /* Resolve the gateway's bound functions, not MATLAB's global symbols. */
  if(nrhs==1 && nlhs==1 && mxIsChar(prhs[0]) && mxGetM(prhs[0])==1 &&
     mxGetNumberOfElements(prhs[0])==18){
    char query[19];
    if(!mxGetString(prhs[0],query,sizeof query) && !strcmp(query,"libis_dependencies")){
#ifdef _WIN64
      const void *slots[]={(const void *)__imp___gmpz_init,(const void *)__imp_mpfr_get_version};
      WCHAR paths[2][32768];
      mxArray *providers[2];
      for(int i=0;i<2;++i){
        HMODULE module;
        DWORD n;
        if(!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,(LPCWSTR)slots[i],&module) ||
           !(n=GetModuleFileNameW(module,paths[i],32768)) || n>=32768)
          mexErrMsgIdAndTxt("libis:providers","Cannot resolve DLL provider.");
        mwSize dims[]={1,n};
        providers[i]=mxCreateCharArray(2,dims);
        memcpy(mxGetChars(providers[i]),paths[i],n*sizeof(WCHAR));
      }
#else
      Dl_info g,m;
      if(!dladdr((const void *)mpz_init,&g) || !dladdr((const void *)mpfr_get_version,&m))
        mexErrMsgIdAndTxt("libis:providers","Cannot resolve GMP and MPFR providers.");
      mxArray *providers[]={mxCreateString(g.dli_fname),mxCreateString(m.dli_fname)};
#endif
      const char *fields[]={"gmp","mpfr","gmp_version","mpfr_version"};
      plhs[0]=mxCreateStructMatrix(1,1,4,fields);
      mxSetFieldByNumber(plhs[0],0,0,providers[0]);
      mxSetFieldByNumber(plhs[0],0,1,providers[1]);
      mxSetFieldByNumber(plhs[0],0,2,mxCreateString(gmp_version));
      mxSetFieldByNumber(plhs[0],0,3,mxCreateString(mpfr_get_version()));
      return;
    }
  }
#endif
  int prec=64,rnd_mode=0;
  char cmd[64];
  saved_handler=libis_set_error_handler(gateway_failure);
  saved_prec=libis_get_default_prec();
  saved_mode=libis_get_round_mode();
  if(nrhs<=N0 || !mxIsChar(prhs[0]) || !IS_NUMR(nrhs,prhs,1) || !IS_NUMR(nrhs,prhs,2) ||
     mxIsComplex(prhs[1]) || mxIsComplex(prhs[2])) MATLAB_ERROR("Invalid command arguments.");
  for(int i=1;i<nrhs;i++) validate_input(prhs[i]);
  double p=mxGetScalar(prhs[1]),r=mxGetScalar(prhs[2]);
  if(!isfinite(p) || p<MPFR_PREC_MIN || p>INT_MAX || p>(double)MPFR_PREC_MAX ||
     floor(p)!=p || (r!=-1 && r!=0 && r!=1)) MATLAB_ERROR("Invalid precision or rounding.");
  prec=(int)p;
  rnd_mode=(int)r;
  if(mxGetM(prhs[0])!=1 || mxGetString(prhs[0],cmd,sizeof cmd) ||
     strlen(cmd)!=mxGetNumberOfElements(prhs[0])) MATLAB_ERROR("Invalid command.");
  const multi_command *entry=lookup_command(cmd,nrhs-N0,nlhs);
  if(STR_EQ(cmd,"get") && (!mxIsChar(prhs[N0+1]) || mxGetNumberOfElements(prhs[N0+1])!=1 ||
     mxGetChars(prhs[N0+1])[0]>127 || !mxGetChars(prhs[N0+1])[0] ||
     !strchr("dzrcRC",mxGetChars(prhs[N0+1])[0])))
    MATLAB_ERROR("Invalid conversion type.");
  if(STR_EQ(cmd,"get_s")){
    if(nrhs!=N0+3 || !mxIsChar(prhs[N0+1]) || mxGetNumberOfElements(prhs[N0+1])!=1 ||
       !IS_NUMR(nrhs,prhs,N0+2)) MATLAB_ERROR("Invalid format arguments.");
    double digits=mxGetScalar(prhs[N0+2]);
    int letter=mxGetChars(prhs[N0+1])[0];
    if(!isfinite(digits) || digits!=floor(digits) || digits < -1 || digits>INT_MAX ||
       letter<=0 || letter>127 || !strchr("eEfFgGaA",letter)) MATLAB_ERROR("Invalid output format.");
  }
  if(strncmp(cmd,"set_",4)==0){
    validate_shape(nrhs-N0,prhs+N0);
    if(STR_EQ(cmd,"set_eye") && (nrhs>N0+3 || mxGetNumberOfElements(prhs[N0+1])>2 ||
       !strchr("rcRC",mxGetChars(prhs[N0])[0])))
      MATLAB_ERROR("Expected a two-dimensional multi identity matrix.");
  }
  libis_set_default_prec(prec);
  if(rnd_mode>0){ libis_set_round_mode(MPFR_RNDU); }
  else if(rnd_mode<0){ libis_set_round_mode(MPFR_RNDD); }
  else               { libis_set_round_mode(MPFR_RNDN); }
  entry->call(nlhs,plhs,nrhs,prhs);
  restore_numeric_state();
  return;
}

// EOF
