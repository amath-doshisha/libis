/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"isys.h"

#define J00 (MAT(JM,0,0,LDJM))
#define J01 (MAT(JM,0,m,LDJM))
#define J10 (MAT(JM,m,0,LDJM))
#define J11 (MAT(JM,m,m,LDJM))
#define Hu  (H[0])
#define Hv  (H[m])
#define Uk  (COL(U,k,LDU))
#define Vk  (COL(V,k,LDV))


/**
 @if en
 @brief Form the block Jacobian for a singular triplet. The lower-right block is −σI−vwᵀ/C.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] JM Square matrix of order m+n.
 @param[in] LDJM Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] u Left vector of length m.
 @param[in] v Right vector of length n.
 @param[in] w Length n.
 @param[in] sigma Input sigma.
 @param[in] C Nonzero divisor.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dhpsvd_jacobi_mat(m, n, JM, LDJM, A, LDA, u, v, w, sigma, C);
 @endcode
 @see libis_dmat_set_zeros(), libis_dmat_diag_sub_scalar(), libis_dmat_copy(), libis_dmat_rank1op(), libis_dmat_copy_t()
 @else
 @brief 特異値と左右特異ベクトルのブロックヤコビ行列を構成。 右下のブロックは −σI−vwᵀ/C。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] JM m+n 次の正方行列。
 @param[in] LDJM 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] u 長さ m の左ベクトル。
 @param[in] v 長さ n の右ベクトル。
 @param[in] w 長さ n。
 @param[in] sigma 入力 sigma。
 @param[in] C 非零の除数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dhpsvd_jacobi_mat(m, n, JM, LDJM, A, LDA, u, v, w, sigma, C);
 @endcode
 @see libis_dmat_set_zeros(), libis_dmat_diag_sub_scalar(), libis_dmat_copy(), libis_dmat_rank1op(), libis_dmat_copy_t()
 @endif
 */
void libis_dhpsvd_jacobi_mat(int m, int n, double *JM, int LDJM, double *A, int LDA, double *u, double *v, double *w, double sigma, double C)
{
  libis_dmat_set_zeros(m+n,m+n,JM,LDJM);           // JM=zeros(m+n,m+n)
  libis_dmat_diag_sub_scalar(m,&J00,LDJM,sigma);   // JM(1:m,1:m)=-sigma*Im;
  libis_dmat_copy(m,n,&J01,LDJM,A,LDA);            // JM(1:m,(m+1):end)=A
  libis_dmat_rank1op(m,n,&J01,LDJM,(-1.0/C),u,w);  // JM(1:m,(m+1):end)=A-(u*w')/C;
  libis_dmat_copy_t(m,n,&J10,LDJM,A,LDA);          // JM((m+1):end,1:m)=A';
  libis_dmat_diag_sub_scalar(n,&J11,LDJM,sigma);  // JM((m+1):end,(m+1):end)=-sigma*In
  libis_dmat_rank1op(n,n,&J11,LDJM,(-1.0/C),v,w);  // JM((m+1):end,(m+1):end)=-sigma*In-(v*w')/C;
}

/**
 @if en
 @brief Refine a singular value and its left and right vectors.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] z Length m. The inner product with u must be nonzero.
 @param[in,out] u Left vector of length m.
 @param[in,out] v Right vector of length n.
 @param[out] Sigma Final singular value. Supply starting vectors in u and v.
 @param[out] E Maximum absolute residual entry, or 1 for DHPSVD_NAN.
 @param[out] Step Iteration count.
 @param[in] debug Diagnostic verbosity.
 @return Iteration status from the DHPSVD constants.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_dhpsvd_1pair(m, n, A, LDA, z, u, v, Sigma, E, Step, debug);
 @endcode
 @see libis_dvec_allocate(), libis_dmat_allocate(), libis_dvec_mul_dmat_t_dvec(), libis_dvec_normalize_dvec(), libis_dinnprod_dvec_dvec()
 @else
 @brief 特異値と左右特異ベクトルを改良。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] z 長さ m。u との内積は非零とする。
 @param[in,out] u 長さ m の左ベクトル。
 @param[in,out] v 長さ n の右ベクトル。
 @param[out] Sigma 最終特異値。初期入力ベクトルは u と v。
 @param[out] E 残差成分の絶対値の最大値。DHPSVD_NAN の場合は 1。
 @param[out] Step 反復回数。
 @param[in] debug 診断出力の詳細度。
 @return DHPSVD の定数で表す反復状態。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_dhpsvd_1pair(m, n, A, LDA, z, u, v, Sigma, E, Step, debug);
 @endcode
 @see libis_dvec_allocate(), libis_dmat_allocate(), libis_dvec_mul_dmat_t_dvec(), libis_dvec_normalize_dvec(), libis_dinnprod_dvec_dvec()
 @endif
 */
int libis_dhpsvd_1pair(int m, int n, double *A, int LDA, double *z, double *u, double *v, double *Sigma, double *E, int *Step, int debug)
{
  int step,step_max,done,info=-1,ret=DHPSVD_NONE,LDJM;
  double *w=NULL,*H=NULL,*JM=NULL,h,e,C=1,eps_e,eps_r,sigma;
  // allocation
  w=libis_dvec_allocate(n);
  H=libis_dvec_allocate(m+n);
  LDJM=m+n; JM=libis_dmat_allocate(LDJM,m+n);
  // constants
  step_max=DHPSVD_STEP_MAX;
  eps_e=DHPSVD_EPS_1ERROR;
  eps_r=DHPSVD_EPS_RESIDUAL;
  if(debug>0){
    printf("[libis_dhpsvd_1pair] eps_e=%.1e log2(eps_e)=%.2f\n",eps_e,log(fabs(eps_e))/log(2));
    printf("[libis_dhpsvd_1pair] eps_r=%.1e log2(eps_r)=%.2f\n",eps_r,log(fabs(eps_r))/log(2));
    printf("[libis_dhpsvd_1pair] step_max=%d\n",step_max);
  }
  // constants
  libis_dvec_mul_dmat_t_dvec(m,n,w,A,LDA,z);                          // w=A'*z
  // compute
  done=0; h=1; e=1;
  for(step=0; !done && step<step_max; step++){
    libis_dvec_normalize_dvec(m,u,u);                              // u=u/sqrt(u'*u)
    libis_dvec_normalize_dvec(n,v,v);                              // v=v/sqrt(v'*v)
    C=libis_dinnprod_dvec_dvec(m,z,u);                                  // C=z'*u
    sigma=libis_dinnprod_dvec_dvec(n,w,v)/C;                            // sigma=(w'*v)/C
    libis_dsvd_residual(m,n,H,A,LDA,u,v,sigma);               // H=[ A*v-sigma*u;  A'*u-sigma*v ]
    e=libis_dnorm_max_dvec(m+n,H);                             // e=max(abs(H))
    libis_dhpsvd_jacobi_mat(m,n,JM,LDJM,A,LDA,u,v,w,sigma,C); // Jacobi matrix
    info=libis_dsolve(m+n,1,H,m+n,JM,LDJM);                   // H=JM\H;
    if(info<0)      { ERROR_EXIT("Error in libis_dhpsvd_1pair(), libis_dsolve, info=%d.\n",info); }
    else if(info>0) { done=2; ret=DHPSVD_SINGULAR; }
    else{
      h=libis_dnorm_max_dvec(m+n,H);                           // h=norm_max(H)
      libis_dvec_sub_dvec_dvec(m,u,u,&Hu);                              // u=u-H(1:m);
      libis_dvec_sub_dvec_dvec(n,v,v,&Hv);                              // v=v-H((m+1):end);
    }
    if(h<eps_e || e<eps_r) { done=1; ret=DHPSVD_CONVERGENT; }
    if(debug>0){ printf("[libis_dhpsvd_1pair] done=%d ret=%d step=%02d log2(e)=%+6.2f log2(h)=%+6.2f sigma=%+.16e\n",done,ret,step,log(fabs(e))/log(2),log(fabs(h))/log(2),sigma); }
  }
  if(!done) { ret=DHPSVD_DIVERGENT; }
  libis_dvec_normalize_sgn_dvec(m,u,u);                            // u=u/sqrt(u'*u)
  libis_dvec_normalize_sgn_dvec(n,v,v);                            // v=v/sqrt(v'*v)
  libis_dvec_mul_dmat_t_dvec(m,n,w,A,LDA,u);                          // w=A'*u
  sigma=libis_dinnprod_dvec_dvec(n,w,v); // w=A^T u and both vectors are unit length
  if(sigma<0) { libis_dvec_mul_dvec_dscalar(m,u,u,-1); sigma=-sigma; }     // if sigma<0
  libis_dsvd_residual(m,n,H,A,LDA,u,v,sigma);                 // H=[ A*v-sigma*u;  A'*u-sigma*v ]
  e=libis_dnorm_max_dvec(m+n,H);                               // e=max(abs(H))
  if(!isfinite(sigma) || !libis_dvec_is_finite(m,u) || !libis_dvec_is_finite(n,v) || !libis_dvec_is_finite(m+n,H)) { ret=DHPSVD_NAN; e=1; }
  if(debug>0){ printf("[libis_dhpsvd_1pair] done=%d ret=%d step=%02d log2(e)=%+6.2f                sigma=%+.16e\n",done,ret,step,log(fabs(e))/log(2),sigma); }
  // free
  w=libis_dvec_free(w);
  H=libis_dvec_free(H);
  JM=libis_dmat_free(JM);
  // return values
  (*Sigma)=sigma;
  (*E)=e;
  (*Step)=step;
  // done
  return ret;
}

/*
int dhpsvd(int m, int n, double *A, int LDA, double *U, int LDU, double *V, int LDV, double *Sigma, int debug)
{
  char msg;
  int t,k,itr,step,LDH,fail,flag,fail_max,info,ret=0;
  double *z=NULL,*H=NULL,*alpha=NULL,e,E,eps;
  // constants
  fail_max=n;
  eps=DHPSVD_EPS_REJECT;
  if(debug>0){
    printf("[dhpsvd] eps=%.1e log2(eps)=%.2f\n",eps,log(fabs(eps))/log(2));
  }
  // allocate
  u=libis_dvec_allocate(m);
  v=libis_dvec_allocate(n);
  z=libis_dvec_allocate(m);
  LDH=m; H=libis_dmat_allocate(m,m);
  alpha=libis_dvec_allocate(m);
  // init
  dmat_eye(m,m,U,LDU);
  dmat_eye(n,n,V,LDV);
  dvec_zeros(m,Sigma);
  dvec_zeros(m,alpha);
  // initialize MT
  libis_init_genrand(0);
  // loop
  t=0; done=0; itr=0;
  for(k=0; !done && k<m; k++){
    dvec_copy(m,z,&Uk); // z=U(:,k)
    if(k==0){
      libis_dvec_set_rand(m,&Uk,2,-1);
      libis_dvec_set_rand(n,&Vk,2,-1);
      dvec_normalize(m,Uk);
      dvec_normalize(n,Vk);
    }
    E=1; flag=1;
    for(fail=0; flag && fail<fail_max; fail++){
      info=dhpsvd_1pari(m,n,A,LDA,z,&Uk,&Vk,&Sigma[k],&E,&step,debug-1);
      t++;
      itr+=step;
      flag=0; msg='O';
      if(!flag && info==DHPSVD_CONVERGENT)                { flag=0; msg='O'; }
      else if(!flag && info!=DHPSVD_CONVERGENT && E<eps)  { flag=0; msg='*'; }
      else if(!flag && info!=DHPSVD_CONVERGENT && E>=eps) { flag=1; msg='X'; }
      if(debug>0){
	if(msg=='X') libis_print_red();
	else if(msg=='*') libis_print_yellow();
	else libis_print_green();
	printf("[libis_dhpeig] t=%03d fail=%03d [%c] %03d/%03d info=%d step=%02d log2(E)=%+6.2f lambda=%+.16e\n",t,fail,msg,k+1,n,info,step,log(fabs(E))/log(2),Lambda[k]);
	libis_print_reset();
      }
      if(flag){
	dvec_rand(m,&Uk,2,-1);
	dvec_rand(n,&Vk,2,-1);
	dvec_normalize(m,&Uk);
	dvec_normalize(n,&Vk);
      }
    }
    if(flag){
      done=1;
    }
    if(!done){
      libis_dhouseholder(0,k,Hu,LDHu,alpha_u,m,u,k,&COL(Hu,k,LDHu),&alpha_u[k]);  // u  -> Hu
      libis_dhouseholder_right(m,m,k,&COL(Hu,k,LDHu),alpha_u[k],U,LDU);   // Hu -> U
    }

    // re-compute Sigma
    Sigma[k]=dsvd_rayleigh_quotient(type[NSVD_TYPE_UV],m,n,A,LDA,&COL(U,k,LDU),&COL(V,k,LDV));
    if(Sigma[k]<0){
      Sigma[k]=-Sigma[k];
      if(type[NSVD_TYPE_UV]=='U') dvec_mul_dscalar(m,&COL(U,k,LDU),&COL(U,k,LDU),-1);
      else                        dvec_mul_dscalar(n,&COL(V,k,LDV),&COL(V,k,LDV),-1);
    }

    // re-compute norm max of residual
    dsvd_residual_f(m,n,A,LDA,&COL(U,k,LDU),&COL(V,k,LDV),Sigma[k],&H[0]);
    dsvd_residual_g(m,n,A,LDA,&COL(U,k,LDU),&COL(V,k,LDV),Sigma[k],&H[m]);
    E=dvec_norm_max(m+n,H);

#ifdef SVD_SNSVD_MESSAGE
    // print
    printf("[snsvd-ht-%s] %03d/%03d step=%02d e=%.0e E=%.0e sigma=%.14e\n",type,k,m,step,e,E,Sigma[k]);
#endif

  }

  // compute v_k for k=m+1,...,n
  dsvd_compute_v_from_complement(m,n,V,LDV);

  // free
  FREE(z);
  FREE(H);
  FREE(alpha);
  // done
  return 0;
}
*/
