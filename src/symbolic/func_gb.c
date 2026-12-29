/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) libis_func_retain(F)

static func_t *unit_basis(func_t *g)
{
  libis_func_del(g);
  g=libis_func_list(1);
  libis_func_aset(g,0,libis_func_one());
  return g;
}

//////////////////////////////////////////////////////////////
//$B%0%l%V%J4pDl(B
//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compute a reduced Groebner basis for the polynomial list supplied to gbasis.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_gbasis_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_poly_list_reduced_groebner(), libis_func_aget(), libis_func_del()
 @else
 @brief gbasis に渡された多項式リストの簡約グレブナー基底を求める。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_gbasis_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_poly_list_reduced_groebner(), libis_func_aget(), libis_func_del()
 @endif
 */
func_t *libis_func_gbasis_eval(func_t *g)
{
  func_t *f=NULL;
  if(g==NULL || !libis_func_is(g,"gbasis") || libis_func_asize(g)!=1){ FUNC_ERROR_ARG1("libis_func_gbasis_eval",g); }
  f=libis_func_poly_list_reduced_groebner(FR(libis_func_aget(g,0)),0);
  g=libis_func_del(g);
  return f;
}

/////////////////////////////////////////////////////////////


/**
 @if en
 @brief Construct the S-polynomial of f and g.
 @param[in] f Transfer one reference to the first nonzero polynomial.
 @param[in] g Transfer one reference to the second nonzero polynomial.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_s(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_poly_lm_lcm(), libis_func_div(), libis_func_poly_get_lt()
 @else
 @brief f と g の S 多項式を求める。
 @param[in] f 第 1 の非零多項式の参照を一つ渡す。
 @param[in] g 第 2 の非零多項式の参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_s(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_poly_lm_lcm(), libis_func_div(), libis_func_poly_get_lt()
 @endif
 */
func_t *libis_func_poly_s(func_t *f, func_t *g)
{
  func_t *lcm=NULL,*a=NULL,*b=NULL,*neg=NULL,*s=NULL;
  if(libis_func_is_poly(f) && libis_func_is_poly(g)){
    neg=libis_func_bigint_int(-1,1);
    lcm=libis_func_poly_lm_lcm(FR(f),FR(g));
    a=libis_func_div(FR(lcm),FR(libis_func_poly_get_lt(f)));
    b=libis_func_div(FR(lcm),FR(libis_func_poly_get_lt(g)));
    f=libis_func_poly_rm_lt(f);
    g=libis_func_poly_rm_lt(g);
    a=libis_func_expand(libis_func_mul(a,FR(f)));
    b=libis_func_mul(FR(neg),b);
    b=libis_func_expand(libis_func_mul(b,FR(g)));
    s=libis_func_expand(libis_func_add(FR(a),FR(b)));
  }
  f=libis_func_del(f);
  g=libis_func_del(g);
  a=libis_func_del(a);
  b=libis_func_del(b);
  neg=libis_func_del(neg);
  lcm=libis_func_del(lcm);
  return s;
}


/**
 @if en
 @brief Compute a Groebner basis by Buchberger’s algorithm. A nonzero constant generates the unit ideal.
 @param[in] f Transfer one owned reference.
 @param[in] debug 0 for silence, 1 for sizes, 2 or more for detailed tracing.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_args_sort(), libis_func_poly_list_monic()
 @else
 @brief Buchberger 法でグレブナー基底を求める。非零定数が得られた場合は 1 のみを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] debug 0 で表示なし、1 で個数、2 以上で詳細を表示する。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_args_sort(), libis_func_poly_list_monic()
 @endif
 */
func_t *libis_func_poly_list_buchberger(func_t *f, int debug)
{
  int i,j,done;
  func_t *s=NULL,*g=NULL,*h=NULL;
  if(!libis_func_is_poly_list(f)){ FUNC_ERROR_ARG1("libis_func_poly_list_buchberger",f); }
  // G:=F
  g=libis_func_clone(FR(f));
  libis_func_a_rm_op(g,libis_func_is_zero);
  for(i=0;i<libis_func_asize(g);i++){
    if(libis_func_is_number(g->a[i])){
      libis_func_del(f);
      return unit_basis(g);
    }
  }
  if(!libis_func_asize(g)){ libis_func_del(f); return g; }
  if(debug==1){ printf("libis_func_poly_list_buchberger: %d",libis_func_asize(g)); fflush(stdout); }
  // repeat
  done=0;
  while(!done){
    // sort G in ascending order
    libis_func_args_sort(g);
    // make G monic
    g=libis_func_poly_list_monic(g);
    if(debug>=2){ printf("sorted="); libis_func_print(g); printf("\n"); }
    // H:=G
    h=libis_func_clone(FR(g));
    if(debug>=2){ printf("<size=%d>\n",libis_func_asize(h)); fflush(stdout); }
    // for each pair {p,q}, p!=q in H
    for(i=0; !done && i<libis_func_asize(h)-1; i++){
      if(debug>=2){ printf("%04d: ",i); fflush(stdout); }
      for(j=i+1; !done && j<libis_func_asize(h); j++){
	// S:=S(p,q)
	s=libis_func_poly_s(FR(h->a[i]),FR(h->a[j]));
	// S:=remainder S(p,q) of H
	s=libis_func_poly_list_div_r(s,FR(h));
	s=libis_func_poly_monic(s);
	if(libis_func_is_zero(s)){
	  if(debug>=2){ printf("0"); fflush(stdout); }
	}else if(libis_func_args_have(g,s)){
	  if(debug>=2){ printf("-"); fflush(stdout); }	
	}else if(libis_func_is_number(s)){
        g=unit_basis(g);
        done=1;
	}else{
	  if(debug>=2){ printf("+"); fflush(stdout); }
	  libis_func_a_append(g,FR(s));
	}
	s=libis_func_del(s);
      }
      if(debug>=2){ printf("\n"); fflush(stdout); }
    }
    if(debug==1){ printf("+%d",libis_func_asize(g)-libis_func_asize(h)); fflush(stdout); }
    if(libis_func_asize(h)==libis_func_asize(g)){ done=1; }
    h=libis_func_del(h);
  }
  if(debug==1){ printf("=%d\n",libis_func_asize(g)); fflush(stdout); }
  f=libis_func_del(f);
  s=libis_func_del(s);
  return g;
}

/**
 @if en
 @brief Compute a Groebner basis by Buchberger’s algorithm with a pair queue. A nonzero constant generates the unit ideal.
 @param[in] f Transfer one owned reference.
 @param[in] debug Trace control.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger_simple(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_args_sort(), libis_func_poly_list_monic(), libis_func_asize()
 @else
 @brief 対を順に処理する Buchberger 法でグレブナー基底を求める。非零定数が得られた場合は 1 のみを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] debug 診断表示の指定。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger_simple(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_args_sort(), libis_func_poly_list_monic(), libis_func_asize()
 @endif
 */
func_t *libis_func_poly_list_buchberger_simple(func_t *f, int debug)
{
  int i,j,k;
  func_t *s=NULL,*g=NULL,*B=NULL;
  if(!libis_func_is_poly_list(f)){ FUNC_ERROR_ARG1("libis_func_poly_list_buchberger_simple",f); }
  // G:=F, sort G in ascending order, and make G monic
  g=libis_func_clone(FR(f));
  libis_func_a_rm_op(g,libis_func_is_zero);
  for(i=0;i<libis_func_asize(g);i++){
    if(libis_func_is_number(g->a[i])){
      libis_func_del(f);
      return unit_basis(g);
    }
  }
  if(!libis_func_asize(g)){ libis_func_del(f); return g; }
  libis_func_args_sort(g);
  g=libis_func_poly_list_monic(g);
  // create index-list B
  k=libis_func_asize(g);
  if(k>65536) LIBIS_FAIL();
  B=libis_func_list((int)((long long)k*(k-1)/2));
  for(k=0, i=0; i<libis_func_asize(g)-1; i++){
    for(j=i+1; j<libis_func_asize(g); j++){
      libis_func_aset(B,k,libis_func_ivec(2));
      B->a[k]->p.ivec->x[0]=i;
      B->a[k]->p.ivec->x[1]=j;
      k++;
    }
  }
  if(debug){ printf("size=%d ",libis_func_asize(g)); fflush(stdout); }
  // repeat them until B is empty
  while(libis_func_asize(B)>0){
    // select (i,j) in B
    i=B->a[0]->p.ivec->x[0];
    j=B->a[0]->p.ivec->x[1];
    if(debug){  fflush(stdout); }
    // S:=S(p,q)
    s=libis_func_poly_s(FR(g->a[i]),FR(g->a[j]));
    // S:=remainder S(p,q) of G
    s=libis_func_poly_list_div_r(s,FR(g));
    s=libis_func_poly_monic(s);
    if(libis_func_is_zero(s)){
      if(debug){ printf("(%d,%d)",i,j); fflush(stdout); }
    }else if(libis_func_args_have(g,s)){
      if(debug){ printf("[%d,%d]",i,j); fflush(stdout); }	
    }else if(libis_func_is_number(s)){
        g=unit_basis(g);
        break;
    }else{
      if(debug){ printf("<%d,%d>",i,j); fflush(stdout); }
      libis_func_a_append(g,FR(s));
      for(k=0; k<libis_func_asize(g)-1; k++){
	libis_func_a_append(B,libis_func_ivec(2));
	B->a[libis_func_asize(B)-1]->p.ivec->x[0]=k;
	B->a[libis_func_asize(B)-1]->p.ivec->x[1]=libis_func_asize(g)-1;
      }
    if(debug){ printf("\nsize=%d ",libis_func_asize(g)); fflush(stdout); }
    }
    s=libis_func_del(s);
    // next
    libis_func_a_rm(B,0);
  }
  if(debug){ printf("\n"); fflush(stdout); }
  g=libis_func_poly_list_monic(g);
  libis_func_args_sort(g);
  f=libis_func_del(f);
  s=libis_func_del(s);
  B=libis_func_del(B);
  return g;
}

/**
 @if en
 @brief Compute a Groebner basis by Buchberger’s algorithm with pair selection. A nonzero constant generates the unit ideal.
 @param[in] f Transfer one owned reference.
 @param[in] debug Trace control.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger_selected(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_args_sort(), libis_func_poly_list_monic(), libis_func_asize()
 @else
 @brief 対を選択する Buchberger 法でグレブナー基底を求める。非零定数が得られた場合は 1 のみを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] debug 診断表示の指定。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_list_buchberger_selected(f, debug);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_args_sort(), libis_func_poly_list_monic(), libis_func_asize()
 @endif
 */
func_t *libis_func_poly_list_buchberger_selected(func_t *f, int debug)
{
  int i,j,k,*I=NULL,i0,j0,flag;
  func_t *s=NULL,*g=NULL,*B=NULL,*Bdone=NULL,*lcm=NULL,*a=NULL,*b=NULL;
  if(!libis_func_is_poly_list(f)){ FUNC_ERROR_ARG1("libis_func_poly_list_buchberger_selected",f); }
  // G:=F, sort G in ascending order, and make G monic
  g=libis_func_clone(FR(f));
  libis_func_a_rm_op(g,libis_func_is_zero);
  for(i=0;i<libis_func_asize(g);i++){
    if(libis_func_is_number(g->a[i])){
      libis_func_del(f);
      return unit_basis(g);
    }
  }
  if(!libis_func_asize(g)){ libis_func_del(f); return g; }
  libis_func_args_sort(g);
  g=libis_func_poly_list_monic(g);
  // create the list of index
  k=libis_func_asize(g);
  if(k>65536) LIBIS_FAIL();
  B=libis_func_list((int)((long long)k*(k-1)/2));
  for(k=0, i=0; i<libis_func_asize(g)-1; i++){
    for(j=i+1; j<libis_func_asize(g); j++){
      libis_func_aset(B,k,libis_func_ivec(2));
      B->a[k]->p.ivec->x[0]=i;
      B->a[k]->p.ivec->x[1]=j;
      k++;
    }
  }
  Bdone=libis_func_list(0);
  // create the list of LCMs
  lcm=libis_func_list(libis_func_asize(B));
  for(k=0; k<libis_func_asize(lcm); k++){
    i=B->a[k]->p.ivec->x[0];
    j=B->a[k]->p.ivec->x[1];
    libis_func_aset(lcm,k,libis_func_var_lcm(FR(libis_func_poly_get_lm(g->a[i])),FR(libis_func_poly_get_lm(g->a[j]))));
  }
  I=libis_ivec_allocate(libis_func_asize(B));
  libis_func_args_sort_with_index(lcm,I);
  libis_func_args_arrange(B,I);
  // repeat them until B is empty
  if(debug){ printf("libis_func_poly_list_buchberger_selected: "); fflush(stdout); }
  while(libis_func_asize(B)>0){
    flag=0;
    // select (i,j) in B
    i=B->a[0]->p.ivec->x[0];
    j=B->a[0]->p.ivec->x[1];
    // a=LCM(g[i],g[j])/(LM(g[i]*LM(g[j]))
    a=libis_func_div(FR(lcm->a[0]),libis_func_mul(FR(libis_func_poly_get_lm(g->a[i])),FR(libis_func_poly_get_lm(g->a[j]))));
    if(libis_func_is_one(a)){
      flag=1;
      if(debug){ printf("-"); fflush(stdout); }
    }
    a=libis_func_del(a);
    // criterion(f[i],f[j],B)
    if(!flag){
      for(k=0; !flag && k<libis_func_asize(g); k++){
	if(k!=i && k!=j){
	  a=libis_func_ivec(2);
	  b=libis_func_ivec(2);
	  if(i<k){ a->p.ivec->x[0]=i; a->p.ivec->x[1]=k; }else{ a->p.ivec->x[0]=k; a->p.ivec->x[1]=i; }
	  if(j<k){ b->p.ivec->x[0]=j; b->p.ivec->x[1]=k; }else{ b->p.ivec->x[0]=k; b->p.ivec->x[1]=j; }
	  if(libis_func_args_have(Bdone,a) && libis_func_args_have(Bdone,b)){
	    a=libis_func_del(a);
	    a=libis_func_div(FR(lcm->a[0]),FR(libis_func_poly_get_lm(g->a[k])));
	    if(libis_func_is_one(a)){
	      flag=1;
	      if(debug){ printf("."); }
	    }
	  }
	  a=libis_func_del(a);
	  b=libis_func_del(b);
	}
      }
    }
    if(!flag){
      // S:=S(p,q)
      s=libis_func_poly_s(FR(g->a[i]),FR(g->a[j]));
      // S:=remainder S(p,q) of G
      s=libis_func_poly_list_div_r(s,FR(g));
      s=libis_func_poly_monic(s);
      if(libis_func_is_zero(s)){
	if(debug){ printf("0"); fflush(stdout); }
      }else if(libis_func_args_have(g,s)){
	if(debug){ printf("="); fflush(stdout); }
      }else if(libis_func_is_number(s)){
        g=unit_basis(g);
        break;
      }else{
	if(debug){ printf("*"); fflush(stdout); }
	libis_func_a_append(g,FR(s));
	for(k=0; k<libis_func_asize(g)-1; k++){
	  libis_func_a_append(B,libis_func_ivec(2));
	  i0=k;
	  j0=libis_func_asize(g)-1;
	  B->a[libis_func_asize(B)-1]->p.ivec->x[0]=i0;
	  B->a[libis_func_asize(B)-1]->p.ivec->x[1]=j0;
	  libis_func_a_append(lcm,libis_func_var_lcm(FR(libis_func_poly_get_lm(g->a[i0])),FR(libis_func_poly_get_lm(g->a[j0]))));
	}
      }
      s=libis_func_del(s);
    }
    // next
    libis_func_a_append(Bdone,FR(B->a[0]));
    libis_func_a_rm(B,0);
    libis_func_a_rm(lcm,0);
    I=libis_ivec_free(I);
    I=libis_ivec_allocate(libis_func_asize(B));
    libis_func_args_sort_with_index(lcm,I);
    libis_func_args_arrange(B,I);
  }
  if(debug){ printf("\n"); fflush(stdout); }
  g=libis_func_poly_list_monic(g);
  libis_func_args_sort(g);
  f=libis_func_del(f);
  s=libis_func_del(s);
  B=libis_func_del(B);
  Bdone=libis_func_del(Bdone);
  lcm=libis_func_del(lcm);
  I=libis_ivec_free(I);
  return g;
}

/**
 @if en
 @brief Remove redundant leading monomials to obtain a minimal Groebner basis.
 @param[in] f Transfer one owned reference.
 @param[in] debug Trace control.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_list_minimal_groebner(f, debug);
 @endcode
 @see libis_func_poly_list_buchberger_selected(), libis_func_asize(), libis_func_poly_can_div(), libis_func_del(), libis_func_a_rm_null()
 @else
 @brief 先頭単項式の整除関係から冗長な式を除き、極小グレブナー基底を求める。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] debug 診断表示の指定。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_list_minimal_groebner(f, debug);
 @endcode
 @see libis_func_poly_list_buchberger_selected(), libis_func_asize(), libis_func_poly_can_div(), libis_func_del(), libis_func_a_rm_null()
 @endif
 */
func_t *libis_func_poly_list_minimal_groebner(func_t *f, int debug)
{
  int i,j;
  func_t *g=NULL,*a=NULL;
  g=libis_func_poly_list_buchberger_selected(FR(f),debug);
  if(g!=NULL){
    for(i=0; i<libis_func_asize(g); i++){
      for(j=0; g->a[i]!=NULL && j<libis_func_asize(g); j++){
	if(i!=j && g->a[j]!=NULL && libis_func_poly_can_div(g->a[i],g->a[j])){
	  g->a[i]=libis_func_del(g->a[i]);
	}
      }
    }
    libis_func_a_rm_null(g);
  }
  libis_func_args_sort(g);
  f=libis_func_del(f);
  a=libis_func_del(a);
  return g;
}

/**
 @if en
 @brief Reduce each polynomial by the others and discard zero remainders.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_list_reduced(f);
 @endcode
 @see libis_func_clone(), libis_func_args_sort(), libis_func_asize(), libis_func_a_rm(), libis_func_aset()
 @else
 @brief 各多項式をほかの多項式で簡約し、余りが零のものを除く。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_list_reduced(f);
 @endcode
 @see libis_func_clone(), libis_func_args_sort(), libis_func_asize(), libis_func_a_rm(), libis_func_aset()
 @endif
 */
func_t *libis_func_poly_list_reduced(func_t *f)
{
  int i;
  func_t *g=NULL,*h=NULL;
  g=libis_func_clone(FR(f));
  libis_func_args_sort(g);
  for(i=0; i<libis_func_asize(g); i++){
    h=libis_func_clone(FR(g));
    libis_func_a_rm(h,i);
    libis_func_aset(g,i,libis_func_poly_list_div_r(FR(g->a[i]),FR(h)));
    h=libis_func_del(h);
    if(libis_func_is_zero(g->a[i])){
      libis_func_a_rm(g,i);
      libis_func_a_rm_null(g);
      i--;
    }
  }
  libis_func_args_sort(g);
  f=libis_func_del(f);
  h=libis_func_del(h);
  return g;
}

/**
 @if en
 @brief Compute a reduced Groebner basis from the polynomial list.
 @param[in] f Transfer one owned reference.
 @param[in] debug Trace control.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_poly_list_reduced_groebner(f, debug);
 @endcode
 @see libis_func_poly_list_minimal_groebner(), libis_func_poly_list_reduced()
 @else
 @brief 多項式リストの簡約グレブナー基底を求める。
 @param[in] f 所有する参照を 1 つ渡す。
 @param[in] debug 診断表示の指定。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_poly_list_reduced_groebner(f, debug);
 @endcode
 @see libis_func_poly_list_minimal_groebner(), libis_func_poly_list_reduced()
 @endif
 */
func_t *libis_func_poly_list_reduced_groebner(func_t *f, int debug)
{
  f=libis_func_poly_list_minimal_groebner(f,debug);
  f=libis_func_poly_list_reduced(f);
  return f;
}

//EOF
