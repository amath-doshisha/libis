/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#define FILE_NAME_LENGTH_MAX 100000
/** @file binary.c Native binary I/O. The layout is ABI dependent. */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <isys.h>
#include <limits.h>
#include <stdint.h>
#ifdef _WIN32
#include <windows.h>
#include <io.h>
#include <fcntl.h>
#else
#include <sys/stat.h>
#include <unistd.h>
#endif

/**
 @if en
 @brief Write a native real record with precision, sign, exponent and limbs.
 @param[in] f Open binary output stream.
 @param[in] x Initialized real with a valid MPFR representation.
 @return Zero on success, nonzero on failure.
 @details The caller owns the stream and must check flushing and closing separately.
 @code{.c}
 int result = libis_real_write(f, x);
 @endcode
 @see mpfr_get_emin_min(), mpfr_get_emax_max(), mpfr_regular_p()
 @else
 @brief 精度・符号・指数・リムを実数レコードに書き出す。
 @param[in] f バイナリ出力ストリーム。
 @param[in] x 有効な MPFR 表現を持つ初期化済みの実数。
 @return 成功なら 0、失敗なら非ゼロ。
 @details ストリームは呼出側が所有し、フラッシュとクローズの結果を別途確認する。
 @code{.c}
 int result = libis_real_write(f, x);
 @endcode
 @see mpfr_get_emin_min(), mpfr_get_emax_max(), mpfr_regular_p()
 @endif
 */
int libis_real_write(FILE *f,const rmulti *x)
{
  if(!f || !x || ferror(f) || x->_mpfr_prec<MPFR_PREC_MIN ||
     x->_mpfr_prec>MPFR_PREC_MAX || x->_mpfr_prec>INT_MAX ||
     (x->_mpfr_sign!=1 && x->_mpfr_sign!=-1)) return 1;
  size_t n=((size_t)x->_mpfr_prec-1)/GMP_NUMB_BITS+1;
  /* Reject malformed native records before writing even the header. */
  if(x->_mpfr_exp!=__MPFR_EXP_ZERO && x->_mpfr_exp!=__MPFR_EXP_INF &&
     x->_mpfr_exp!=__MPFR_EXP_NAN){
    unsigned pad=GMP_NUMB_BITS-1-(unsigned)((x->_mpfr_prec-1)%GMP_NUMB_BITS);
    if(!x->_mpfr_d || x->_mpfr_exp<mpfr_get_emin_min() ||
       x->_mpfr_exp>mpfr_get_emax_max() ||
       (x->_mpfr_d[n-1]>>(GMP_NUMB_BITS-1))!=1 ||
       (x->_mpfr_d[0]&(((mp_limb_t)1<<pad)-1))) return 1;
#if GMP_NAIL_BITS
    for(size_t i=0;i<n;i++) if(x->_mpfr_d[i]>GMP_NUMB_MASK) return 1;
#endif
  }
  if(fwrite(&x->_mpfr_prec,sizeof x->_mpfr_prec,1,f)!=1 ||
     fwrite(&x->_mpfr_sign,sizeof x->_mpfr_sign,1,f)!=1 ||
     fwrite(&x->_mpfr_exp,sizeof x->_mpfr_exp,1,f)!=1) return 1;
  if(mpfr_regular_p(x)) return fwrite(x->_mpfr_d,sizeof(mp_limb_t),n,f)!=n || ferror(f);
  mp_limb_t zero=0;
  for(size_t i=0;i<n;i++) if(fwrite(&zero,sizeof zero,1,f)!=1) return 1;
  return ferror(f)!=0;
}

/**
 @if en
 @brief Read a pair of real records as a complex number.
 @param[in] f Binary input stream. The caller closes it.
 @return Owned value for libis_cmfree(), or NULL on failure.
 @details Read the real part first and the imaginary part second. The stream can advance on failure.
 @code{.c}
 cmulti * result = libis_complex_read_record(f);
 @endcode
 @see libis_real_read()
 @else
 @brief 二つの実数レコードを複素数として読む。
 @param[in] f 呼出側が閉じるバイナリ入力ストリーム。
 @return 成功時は libis_cmfree() で解放する値。失敗時は NULL。
 @details 実部、虚部の順に読み取る。失敗時もストリームの位置が進む場合がある。
 @code{.c}
 cmulti * result = libis_complex_read_record(f);
 @endcode
 @see libis_real_read()
 @endif
 */
cmulti *libis_complex_read_record(FILE *f)
{
  cmulti *z=calloc(1,sizeof *z);
  if(!z) return NULL;
  if(libis_real_read(f,&C_R(z)) || libis_real_read(f,&C_I(z))) return libis_cmfree(z);
  return z;
}

/** Size of one entry in the in-memory representation. */
static size_t width(char type)
{
  switch(type){
    case 'd': return sizeof(double);
    case 'z': return sizeof(dcomplex);
    case 'r': return sizeof(rmulti *);
    case 'c': return sizeof(cmulti *);
    default: return 0;
  }
}

/** Exact conversion of a binary64 component. */
static rmulti *from_double(double v)
{
  rmulti *r=malloc(sizeof *r);
  if(r){ mpfr_init2(r,53); mpfr_set_d(r,v,MPFR_RNDN); }
  return r;
}

/** Read one element, using the supported conversions. */
static int read_one(FILE *f,char src,char dst,void *data,int k)
{
  dcomplex v={0,0};
  rmulti *r=NULL;
  if(src=='d' && fread(&Z_R(v),sizeof(double),1,f)!=1) return 1;
  if(src=='z' && fread(&v,sizeof v,1,f)!=1) return 1;
  if(dst=='d'){ ((double *)data)[k]=Z_R(v); return 0; }
  if(dst=='z'){ ((dcomplex *)data)[k]=v; return 0; }
  if(src=='c'){
    cmulti *z=libis_complex_read_record(f);
    if(!z) return 1;
    ((cmulti **)data)[k]=z;
    return 0;
  }
  if(src=='r'){
    if(libis_real_read(f,&r)) return 1;
  }else r=from_double(Z_R(v));
  if(!r) return 1;
  if(dst=='r'){ ((rmulti **)data)[k]=r; return 0; }
  cmulti *z=malloc(sizeof *z);
  if(!z){ libis_rmfree(r); return 1; }
  C_R(z)=r;
  if(src=='r'){
    C_I(z)=malloc(sizeof(rmulti));
    if(C_I(z)){ mpfr_init(C_I(z)); mpfr_set_zero(C_I(z),1); }
  }else C_I(z)=from_double(Z_I(v));
  if(!C_I(z)){ libis_cmfree(z); return 1; }
  ((cmulti **)data)[k]=z;
  return 0;
}

/**
 @if en
 @brief Read typed vector or column-major matrix storage.
 @param[in] path Literal input filename.
 @param[in] type Element code d, z, r or c for double, double complex, multiple-precision real or multiple-precision complex.
 @param[in] matrix Zero for a vector, nonzero for a column-major matrix.
 @param[out] rows Row count or vector length.
 @param[out] cols Column count, one for a vector. Must be distinct from rows.
 @param[out] out Receives an owned array of double, dcomplex, rmulti pointers or cmulti pointers for d, z, r or c, respectively.
 @return 0 on success, 1 for invalid arguments, open failure, incomplete tag or unsupported conversion, 2 for invalid dimensions after tag acceptance, subsequent read or allocation failures, or a close error.
 @details The function opens and closes the file. In addition to matching types, it supports d to z, r or c, and z or r to c. A z vector can also be read as r, discarding imaginary parts. A close error takes precedence. Failure clears valid outputs to zero or NULL. Release the result with the vector or matrix release function for type.
 @code{.c}
 int result = libis_binary_load(path, type, matrix, rows, cols, out);
 @endcode
 @see libis_rvec_free(), libis_cvec_free()
 @else
 @brief 型指定でベクトルまたは列優先の行列を読み込む。
 @param[in] path 書式展開しない入力ファイル名。
 @param[in] type 要素型。d は倍精度実数、z は倍精度複素数、r は多倍長実数、c は多倍長複素数。
 @param[in] matrix ベクトルなら 0、列優先の行列なら非ゼロ。
 @param[out] rows 行数またはベクトル長。
 @param[out] cols 列数。ベクトルでは 1。rows とは別の格納先を指定する。
 @param[out] out d、z、r、c に応じて double、dcomplex、rmulti へのポインタ、cmulti へのポインタの配列を受け取る。所有権は呼出側に移る。
 @return 成功は 0。引数不正、開けない場合、タグ不足、未対応形式・変換は 1。タグ受理後の寸法不正、読込・確保・クローズ失敗は 2。
 @details ファイルの開閉は関数が行う。同型のほか、d から z・r・c へ、z・r から c へ変換できる。ベクトルのみ z から r への変換も可能で、虚部は破棄する。クローズ失敗を優先する。失敗時は有効な出力先を 0 または NULL にする。成功時は型に対応するベクトル・行列の解放関数で解放する。
 @code{.c}
 int result = libis_binary_load(path, type, matrix, rows, cols, out);
 @endcode
 @see libis_rvec_free(), libis_cvec_free()
 @endif
 */
int libis_binary_load(const char *path,char type,int matrix,int *rows,int *cols,void **out)
{
  if(out) *out=NULL;
  if(rows) *rows=0;
  if(cols) *cols=0;
  if(!path || !width(type) || !rows || !cols || rows==cols || !out) return 1;
  FILE *f=fopen(path,"rb");
  if(!f) return 1;
  char tag[4];
  int m=0,n=1,k=0,status=1;
  void *data=NULL;
  if(fread(tag,1,4,f)!=4 || memcmp(tag+1,matrix?"mat":"vec",3)) goto done;
  char src=tag[0];
  if(src!=type && src!='d' && !(type=='c' && (src=='z'||src=='r')) &&
     !(type=='r' && !matrix && src=='z')) goto done;
  status=2;
  if(fread(&m,sizeof m,1,f)!=1 || (matrix && fread(&n,sizeof n,1,f)!=1) ||
     m<=0 || n<=0 || m>INT_MAX/n || (size_t)(m*n)>SIZE_MAX/width(type)) goto done;
  /* Do not reserve an entire array based only on an untrusted header. */
  int total=m*n;
  int capacity=total<1024?total:1024;
  data=malloc((size_t)capacity*width(type));
  if(!data) goto done;
  while(k<total){
    if(k==capacity){
      capacity=capacity>total/2 ? total : 2*capacity;
      void *next=realloc(data,(size_t)capacity*width(type));
      if(!next) goto done;
      data=next;
    }
    if(src==type && (type=='d'||type=='z')){
      size_t count=(size_t)(capacity-k);
      if(fread((char *)data+(size_t)k*width(type),width(type),count,f)!=count) goto done;
      k=capacity;
    }else{
      if(read_one(f,src,type,data,k)) goto done;
      k++;
    }
  }
  if(ferror(f)) goto done;
  status=0;
done:
  if(fclose(f)) status=2;
  if(status){
    if(type=='r') libis_rvec_free(k,data);
    else if(type=='c') libis_cvec_free(k,data);
    else free(data);
  }else{
    *rows=m; *cols=n; *out=data;
  }
  return status;
}

/** Write complete columns, skipping any padding in the leading dimension. */
static int write_data(FILE *f,char type,int matrix,int m,int n,const void *data,int ld)
{
  char tag[4];
  memcpy(tag,matrix?"_mat":"_vec",4);
  tag[0]=type;
  if(fwrite(tag,1,4,f)!=4 || fwrite(&m,sizeof m,1,f)!=1 ||
     (matrix && fwrite(&n,sizeof n,1,f)!=1)) return 1;
  for(int j=0;j<n;j++){
    if(type=='d'||type=='z'){
      const char *col=(const char *)data+(size_t)(ld*j)*width(type);
      if(fwrite(col,width(type),(size_t)m,f)!=(size_t)m) return 1;
    }else for(int i=0;i<m;i++){
      if(type=='r'){
        if(libis_real_write(f,((rmulti *const *)data)[ld*j+i])) return 1;
      }else{
        cmulti *z=((cmulti *const *)data)[ld*j+i];
        if(!z || libis_real_write(f,C_R(z)) || libis_real_write(f,C_I(z))) return 1;
      }
    }
  }
  return 0;
}

/**
 @if en
 @brief Write m by n entries, omitting column padding.
 @param[in] path Literal destination filename.
 @param[in] type Element code d, z, r or c for double, double complex, multiple-precision real or multiple-precision complex.
 @param[in] matrix Zero for a vector, nonzero for a column-major matrix.
 @param[in] m Positive row count or vector length.
 @param[in] n Positive column count. Pass one for a vector.
 @param[in] data Borrowed elements of the specified type.
 @param[in] ld Column stride in elements, at least m. The product ld*n must fit in int.
 @return Zero on success, nonzero on failure.
 @details Write a temporary file in the destination directory. Replace the destination only after writing, flushing and closing succeed.
 @code{.c}
 int result = libis_binary_save(path, type, matrix, m, n, data, ld);
 @endcode
 @see binary.c
 @else
 @brief 列間の余白を除き m 行 n 列を保存。
 @param[in] path 書式展開しない保存先ファイル名。
 @param[in] type 要素型。d は倍精度実数、z は倍精度複素数、r は多倍長実数、c は多倍長複素数。
 @param[in] matrix ベクトルなら 0、列優先の行列なら非ゼロ。
 @param[in] m 正の行数またはベクトル長。
 @param[in] n 正の列数。ベクトルなら 1。
 @param[in] data 指定された型の要素列。所有権は呼出側に残る。
 @param[in] ld 列間隔（要素数）。m 以上で、ld*n が int に収まる値。
 @return 成功なら 0、失敗なら非ゼロ。
 @details 保存先と同じディレクトリに一時ファイルを作る。書き込み、フラッシュ、クローズがすべて成功した後に保存先を置き換える。
 @code{.c}
 int result = libis_binary_save(path, type, matrix, m, n, data, ld);
 @endcode
 @see binary.c
 @endif
 */
int libis_binary_save(const char *path,char type,int matrix,int m,int n,const void *data,int ld)
{
  if(!path || !*path || !width(type) || !data || m<=0 || n<=0 || ld<m ||
     (!matrix && n!=1) || ld>INT_MAX/n || (size_t)(ld*n)>SIZE_MAX/width(type)) return 1;
  char tmp[FILE_NAME_LENGTH_MAX+32];
  if(strlen(path)>FILE_NAME_LENGTH_MAX) return 1;
  strcpy(tmp,path);
  strcat(tmp,".tmp.XXXXXX");
#ifdef _WIN32
  DWORD attr=GetFileAttributesA(path);
  if(attr!=INVALID_FILE_ATTRIBUTES && (attr&(FILE_ATTRIBUTE_DIRECTORY|FILE_ATTRIBUTE_REPARSE_POINT))) return 1;
  HANDLE handle=INVALID_HANDLE_VALUE;
  for(int i=0;i<100;i++){
    snprintf(tmp,sizeof tmp,"%s.tmp.%lu.%d",path,(unsigned long)GetCurrentProcessId(),i);
    handle=CreateFileA(tmp,GENERIC_WRITE,0,NULL,CREATE_NEW,FILE_ATTRIBUTE_NORMAL,NULL);
    if(handle!=INVALID_HANDLE_VALUE) break;
    if(GetLastError()!=ERROR_FILE_EXISTS) return 1;
  }
  if(handle==INVALID_HANDLE_VALUE) return 1;
  int fd=_open_osfhandle((intptr_t)handle,_O_WRONLY|_O_BINARY);
  if(fd<0){ CloseHandle(handle); remove(tmp); return 1; }
  FILE *f=_fdopen(fd,"wb");
  if(!f){ _close(fd); remove(tmp); return 1; }
#else
  struct stat st;
  int existed=lstat(path,&st)==0;
  if(existed && !S_ISREG(st.st_mode)) return 1;
  int fd=mkstemp(tmp);
  if(fd<0) return 1;
  FILE *f=fdopen(fd,"wb");
  if(!f){ close(fd); remove(tmp); return 1; }
#endif
  /* Buffered output can fail after a full fwrite count. Always close once,
     including on error, and publish only a completed temporary file. */
  int bad=write_data(f,type,matrix,m,n,data,ld) || fflush(f)!=0 || ferror(f);
#ifndef _WIN32
  if(!bad && existed && fchmod(fd,st.st_mode&0777)) bad=1;
#endif
  if(fclose(f)) bad=1;
  if(!bad){
#ifdef _WIN32
    bad=!MoveFileExA(tmp,path,MOVEFILE_REPLACE_EXISTING);
#else
    bad=rename(tmp,path)!=0;
#endif
  }
  if(bad) remove(tmp);
  return bad;
}
