/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
//#include<strings.h>
#include<string.h>
#include<limits.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_ivec.h"

#if defined(__APPLE__) && defined(__GNUC__) && !defined(__clang__)
/* GCC emulated TLS registers a pthread destructor in the gateway. MATLAB
   can unload it before the interpreter thread exits. Store the callback
   directly in a key with no thread destructor and release it at unload. */
#include <pthread.h>
static pthread_key_t handler_key;
static pthread_once_t handler_once=PTHREAD_ONCE_INIT;
static int handler_ready;
static void create_handler_key(void)
{
  if(pthread_key_create(&handler_key,NULL)) abort();
  handler_ready=1;
}
static void __attribute__((destructor)) release_handler_key(void)
{
  if(handler_ready) pthread_key_delete(handler_key);
}
static libis_error_handler current_handler(void)
{
  if(pthread_once(&handler_once,create_handler_key)) abort();
  return (libis_error_handler)pthread_getspecific(handler_key);
}
#elif defined(_MSC_VER)
static __declspec(thread) libis_error_handler error_handler;
#else
static _Thread_local libis_error_handler error_handler;
#endif

/**
 @if en
 @brief Replace the fatal-error callback and return the previous one.
 @param[in] handler Input handler.
 @return Previous callback.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `previous`.
 @code{.c}
 libis_error_handler result = libis_set_error_handler(handler);
 @endcode
 @see strings.c
 @else
 @brief 致命的エラーの処理関数を交換して旧設定を返す。
 @param[in] handler 入力 handler。
 @return 変更前の処理関数。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `previous`。
 @code{.c}
 libis_error_handler result = libis_set_error_handler(handler);
 @endcode
 @see strings.c
 @endif
 */
libis_error_handler libis_set_error_handler(libis_error_handler handler)
{
#if defined(__APPLE__) && defined(__GNUC__) && !defined(__clang__)
  libis_error_handler previous=current_handler();
  if(pthread_setspecific(handler_key,(void *)handler)) abort();
#else
  libis_error_handler previous=error_handler;
  error_handler=handler;
#endif
  return previous;
}

/**
 @if en
 @brief Invoke the registered handler and exit with failure if it returns.
 @param[in] function Input function.
 @param[in] line Input line.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 libis_fatal(function, line);
 @endcode
 @see strings.c
 @else
 @brief 登録関数を呼び、復帰した場合は失敗終了。
 @param[in] function 入力 function。
 @param[in] line 入力 line。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_fatal(function, line);
 @endcode
 @see strings.c
 @endif
 */
void libis_fatal(const char *function,int line)
{
#if defined(__APPLE__) && defined(__GNUC__) && !defined(__clang__)
  libis_error_handler error_handler=current_handler();
#endif
  if(error_handler) error_handler(function,line);
  fprintf(stderr,"libis error at %s:%d\n",function,line);
  exit(EXIT_FAILURE);
}

static int __strings_obj_id=0;

/////////////////////////////////////////////

/**
 @if en
 @brief Copy text after trimming characters in skip.
 @param[in] str NUL-terminated text.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `NULL`, `p`.
 @code{.c}
 char * result = char_new(str, skip);
 @endcode
 @see char_match_any()
 @else
 @brief skip の文字を端から取り除いて文字列を複製。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `NULL`, `p`。
 @code{.c}
 char * result = char_new(str, skip);
 @endcode
 @see char_match_any()
 @endif
 */
char *char_new(char *str, char *skip)
{
  size_t len;
  char *p=NULL;
  if(str==NULL){
    p=NULL;
  }else{
    while(char_match_any(*str,skip,NULL)){ str++; }
    len=strlen(str);
    while(len>0 && char_match_any(*(str+len-1),skip,NULL)){ len--; }
    p=(char*)malloc(sizeof(char)*(len+1));
    if(p==NULL){ return NULL; }
    memcpy(p,str,len);
    p[len]='\0';
  }
  return p;
}

/**
 @if en
 @brief Release a string and return NULL.
 @param[in] p Ownership transferred.
 @return NULL.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `NULL`.
 @code{.c}
 char * result = char_del(p);
 @endcode
 @see strings.c
 @else
 @brief 文字列を解放して NULL を返す。
 @param[in] p 所有権を渡す。
 @return NULL。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `NULL`。
 @code{.c}
 char * result = char_del(p);
 @endcode
 @see strings.c
 @endif
 */
char *char_del(char *p)
{
  if(p!=NULL){ free(p); }
  return NULL;
}

////////////////////////////////////////////////

/**
 @if en
 @brief Duplicate a NUL-terminated string.
 @param[in] str NUL-terminated text.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `NULL`, `p`.
 @code{.c}
 char * result = char_clone(str);
 @endcode
 @see strings.c
 @else
 @brief NUL 終端文字列を複製。
 @param[in] str NUL 終端文字列。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `NULL`, `p`。
 @code{.c}
 char * result = char_clone(str);
 @endcode
 @see strings.c
 @endif
 */
char *char_clone(char *str)
{
  char *p=NULL;
  if(!str) return NULL;
  size_t size=strlen(str)+1;
  p=malloc(size);
  if(!p) LIBIS_FAIL();
  memcpy(p,str,size);
  return p;
}

////////////////////////////////////////////////

/**
 @if en
 @brief Release the old string and make a trimmed copy.
 @param[in] old_str Ownership transferred.
 @param[in] str NUL-terminated text.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `char_new(str,skip)`.
 @code{.c}
 char * result = char_renew(old_str, str, skip);
 @endcode
 @see char_del()
 @else
 @brief 旧文字列を解放して端を整えた文字列を複製。
 @param[in] old_str 所有権を渡す。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `char_new(str,skip)`。
 @code{.c}
 char * result = char_renew(old_str, str, skip);
 @endcode
 @see char_del()
 @endif
 */
char *char_renew(char *old_str, char *str, char *skip)
{
  old_str=char_del(old_str);
  return char_new(str,skip);
}

////////////////////////////////////////////////

#define CHAR_RENEW_SPRINTF_BUF 10000

/**
 @if en
 @brief Format a replacement string and release the old one.
 @param[in] old Ownership transferred.
 @param[in] skip Characters to skip.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `char_renew(old,buf,skip)`.
 @code{.c}
 char * result = char_renew_sprintf(old, skip, "%s", "data.bin");
 @endcode
 @see char_del()
 @else
 @brief 書式から置換文字列を作り旧文字列を解放。
 @param[in] old 所有権を渡す。
 @param[in] skip 読み飛ばす文字。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `char_renew(old,buf,skip)`。
 @code{.c}
 char * result = char_renew_sprintf(old, skip, "%s", "data.bin");
 @endcode
 @see char_del()
 @endif
 */
char *char_renew_sprintf(char *old, char *skip, char* fmt, ...)
{
  char buf[CHAR_RENEW_SPRINTF_BUF+1];
  va_list argp;
  va_start(argp,fmt);
  LIBIS_VFORMAT(buf,fmt,argp);
  old=char_del(old);
  return char_renew(old,buf,skip);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Append text and release the original buffer.
 @param[in] str_old Ownership transferred.
 @param[in] str_append Input str_append.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `str_new`.
 @code{.c}
 char * result = char_cat(str_old, str_append);
 @endcode
 @see char_del()
 @else
 @brief 末尾に文字列を連結して旧領域を解放。
 @param[in] str_old 所有権を渡す。
 @param[in] str_append 入力 str_append。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `str_new`。
 @code{.c}
 char * result = char_cat(str_old, str_append);
 @endcode
 @see char_del()
 @endif
 */
char *char_cat(char *str_old, char *str_append)
{
  char *str_new=NULL;
  size_t a=strlen(str_old),b=strlen(str_append);
  if(a>(size_t)-1-b-1) LIBIS_FAIL();
  str_new=malloc(a+b+1);
  if(!str_new) LIBIS_FAIL();
  memcpy(str_new,str_old,a);
  memcpy(str_new+a,str_append,b+1);
  str_old=char_del(str_old);
  return str_new;
}

////////////////////////////////////////////////


/**
 @if en
 @brief Compare two strings.
 @param[in] a Input a.
 @param[in] b Input b.
 @return Compare two strings (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `1`, `-1`, `+1`, `strcmp(a,b)`.
 @code{.c}
 int result = char_cmp(a, b);
 @endcode
 @see strings.c
 @else
 @brief 二つの文字列を比較。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @return 二つの文字列を比較（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `1`, `-1`, `+1`, `strcmp(a,b)`。
 @code{.c}
 int result = char_cmp(a, b);
 @endcode
 @see strings.c
 @endif
 */
int char_cmp(char *a, char *b)
{
  if(a==NULL && b==NULL){ return 1; } // a=b
  if(a==NULL){ return -1; }           // a<b
  if(b==NULL){ return +1; }           // a>b
  return strcmp(a,b);
}

/**
 @if en
 @brief Test string equality.
 @param[in] a Input a.
 @param[in] b Input b.
 @return Test string equality (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `char_cmp(a,b)==0`.
 @code{.c}
 int result = char_eq(a, b);
 @endcode
 @see strings.c
 @else
 @brief 文字列の一致を判定。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @return 文字列の一致を判定（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `char_cmp(a,b)==0`。
 @code{.c}
 int result = char_eq(a, b);
 @endcode
 @see strings.c
 @endif
 */
int char_eq(char *a, char *b)
{
  return char_cmp(a,b)==0;
}


////////////////////////////////////////////////////////

/**
 @if en
 @brief Find the first occurrence of c and optionally report its offset.
 @param[in] c Input c.
 @param[in] str NUL-terminated text.
 @param[out] pos Optional offset pointer.
 @return Find the first occurrence of c and optionally report its offset (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `0`, `value`.
 @code{.c}
 int result = char_match_any(c, str, pos);
 @endcode
 @see strings.c
 @else
 @brief c が最初に現れる位置を検索し必要なら位置を返す。
 @param[in] c 入力 c。
 @param[in] str NUL 終端文字列。
 @param[out] pos 位置の格納先。NULL 可。
 @return c が最初に現れる位置を検索し必要なら位置を返す（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `0`, `value`。
 @code{.c}
 int result = char_match_any(c, str, pos);
 @endcode
 @see strings.c
 @endif
 */
int char_match_any(char c, char *str, int *pos)
{
  int value=0;
  if(str==NULL) return 0;
  if(pos!=NULL) (*pos)=0;
  while(!value && (*str)!='\0'){
    if(c==(*str)){ value=1; }
    else{ if(pos!=NULL) (*pos)++; }
    str++;
  }
  return value;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for a character from the specified set.
 @param[in] s Input s.
 @param[in] c Input c.
 @return Test for a character from the specified set (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `0`, `ret`.
 @code{.c}
 int result = str_has_any_char(s, c);
 @endcode
 @see char_match_any()
 @else
 @brief 指定文字集合のいずれかを含むか判定。
 @param[in] s 入力 s。
 @param[in] c 入力 c。
 @return 指定文字集合のいずれかを含むか判定（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `0`, `ret`。
 @code{.c}
 int result = str_has_any_char(s, c);
 @endcode
 @see char_match_any()
 @endif
 */
int str_has_any_char(char *s, char *c)
{
  int ret=0;
  if(s==NULL || c==NULL){ return 0; }
  while(ret==0 && (*s)!='\0'){
    if(char_match_any((*s),c,NULL)){ ret=1; }
    s++;
  }
  return ret;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Build a mask for paired delimiters.
 @param[in] s Input s.
 @param[in] mask_begin Input mask_begin.
 @param[in] mask_end Input mask_end.
 @return Owned result if non-NULL. Release with char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `mask`.
 @code{.c}
 char * result = str_create_mask(s, mask_begin, mask_end);
 @endcode
 @see char_match_any(), char_del()
 @else
 @brief 対になる区切り記号のマスクを生成。
 @param[in] s 入力 s。
 @param[in] mask_begin 入力 mask_begin。
 @param[in] mask_end 入力 mask_end。
 @return 非 NULL の結果は char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `mask`。
 @code{.c}
 char * result = str_create_mask(s, mask_begin, mask_end);
 @endcode
 @see char_match_any(), char_del()
 @endif
 */
char *str_create_mask(char *s, char *mask_begin, char *mask_end)
{
  size_t n,count,i;
  int k;
  char *mask=NULL,*m=NULL;
  if(!s || (mask_begin && (!mask_end || strlen(mask_end)<strlen(mask_begin)))) LIBIS_FAIL();
  n=strlen(s);
  if(n>(SIZE_MAX-3)/2) LIBIS_FAIL();
  mask=malloc(n+1);
  m=malloc(2*n+3);
  if(!mask || !m){ free(mask); free(m); LIBIS_FAIL(); }
  for(count=0, i=0; i<n; i++){
    if(char_match_any(s[i],mask_begin,&k)){
      m[2*count]=mask_end[k]; m[2*count+1]='\0';
      if(count==0) mask[i]='('; else mask[i]='*';
      count++;
    }else if(count>0 && char_match_any(s[i],m+2*(count-1),&k)){
      count--;
      if(count==0) mask[i]=')'; else mask[i]='*';
    }else if(count>0){
      mask[i]='*';
    }else{
      mask[i]='.';
    }
  }
  mask[n]='\0';
  m=char_del(m);
  return mask;
}

#define STR_DIGITS    "0123456789"
#define STR_ALPHA     "abcdefghijklmnopqrstuvwxyz"
#define STR_ALPHA_ALL "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
#define STR_IDENT     "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_"
#define STR_SIGN      "+-"
#define STR_POINT     "."
#define STR_EXP       "eE"

/**
 @if en
 @brief Match a pattern respecting masked regions.
 @param[in] s Input s.
 @param[in] p0 Input p0.
 @param[in] mask_begin Input mask_begin.
 @param[in] mask_end Input mask_end.
 @return Match a pattern respecting masked regions (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `matched`.
 @code{.c}
 int result = str_match(s, p0, mask_begin, mask_end);
 @endcode
 @see str_create_mask(), char_match_any(), char_del()
 @else
 @brief マスク領域を考慮してパターンを照合。
 @param[in] s 入力 s。
 @param[in] p0 入力 p0。
 @param[in] mask_begin 入力 mask_begin。
 @param[in] mask_end 入力 mask_end。
 @return マスク領域を考慮してパターンを照合（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `matched`。
 @code{.c}
 int result = str_match(s, p0, mask_begin, mask_end);
 @endcode
 @see str_create_mask(), char_match_any(), char_del()
 @endif
 */
int str_match(char *s, char *p0, char *mask_begin, char *mask_end)
{
  char *p=NULL;
  char *m0=NULL,*m=NULL;
  int done=0,matched=0,dp=1,ds=1,count=0,doing=0;
  // マスクの抜き出し
  m0=str_create_mask(s,mask_begin,mask_end);
  // 不一致になるか，パターンの最後まで到達するまでループを継続
  count=0; p=p0; m=m0;
  while(!done){
    // 文字どうしのチェック
    if     ((*p)=='^')                  { dp=1; ds=0; matched=1; } // 先頭指定^がある場合はマッチングを開始する
    else if((*p)=='%' && (*(p+1))=='^') { dp=2; ds=1; if((*m)!='*' && (*s)=='^') matched=1; else matched=0; }     // %^
    else if((*p)=='%' && (*(p+1))=='?') { dp=2; ds=1; if((*m)!='*' && (*s)=='?') matched=1; else matched=0; }     // %?
    else if((*p)=='%' && (*(p+1))=='+') { dp=2; ds=1; if((*m)!='*' && (*s)=='+') matched=1; else matched=0; }     // %+
    else if((*p)=='%' && (*(p+1))=='*') { dp=2; ds=1; if((*m)!='*' && (*s)=='*') matched=1; else matched=0; }     // %*
    else if((*p)=='%' && (*(p+1))=='s') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s)," \t\n",NULL); else matched=0; }       // %s 空白
    else if((*p)=='%' && (*(p+1))=='p') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s),"+-",NULL); else matched=0; }          // %p +-
    else if((*p)=='%' && (*(p+1))=='d') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s),STR_DIGITS,NULL); else matched=0; }    // %d 数字
    else if((*p)=='%' && (*(p+1))=='a') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s),STR_ALPHA,NULL); else matched=0; }     // %a アルファベット小文字
    else if((*p)=='%' && (*(p+1))=='A') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s),STR_ALPHA_ALL,NULL); else matched=0; } // %A アルファベット
    else if((*p)=='%' && (*(p+1))=='I') { dp=2; ds=1; if((*m)!='*') matched=char_match_any((*s),STR_IDENT,NULL); else matched=0; }     // %I 識別子
    else if((*p)=='%' && (*(p+1))=='(') { dp=2; ds=1; if((*m)=='(') matched=1; else matched=0; }                                       // %( マスク開始
    else if((*p)=='%' && (*(p+1))==')') { dp=2; ds=1; if((*m)==')') matched=1; else matched=0; }                                       // %) マスク終了
    else if((*p)=='%' && (*(p+1))=='m') { dp=2; ds=1; if((*m)=='*') matched=1; else matched=0; }                                       // %m マスク途中
    else                                { dp=1; ds=1; if((*m)!='*' && (*s)==(*p)) { matched=1; } else { matched=0; } }                 // 一文字
    // 0回または1回の繰り返し
    if((*(p+dp))=='?'){
      if(!matched){ ds=0; }
      matched=1; dp++;
    }
    // 1回以上の繰り返し
    if((*(p+dp))=='+'){
      if(matched){ count++; dp=0; }
      else{
	if(count){ matched=1; } else{ matched=0; }
	count=0; ds=0; dp++;
      }
    }
    // 0回以上の繰り返し
    if((*(p+dp))=='*'){
      if(matched){ count++; dp=0; }
      else       { count=0; dp++; ds=0; matched=1; }
    }
    // 次のパターンへ移動
    if     (doing  &&  matched)              { doing=1; matched=1; p+=dp; }
    else if(doing  && !matched && (*p0)=='^'){ doing=1; matched=0; while((*p)!='\0') p++; } // 先頭指定^がある場合は，マッチングを終了
    else if(doing  && !matched && (*p0)!='^'){ doing=0; matched=0; p=p0; }                  // 先頭指定^がない場合は，マッチングを最初からやり直す
    else if(!doing &&  matched)              { doing=1; matched=1; p+=dp; }                 // マッチングを開始する
    else if(!doing && !matched)              { doing=0; matched=0; }                        // マッチングを未開始のまま継続する
    // 次の文字へ移動
    if((*s)=='\0'){ ds=0; }
    s+=ds;
    m+=ds;
    // 終了？
    if((*p)=='\0'){
      if(doing && matched){ done=1; matched=1; }
      else                { done=1; matched=0; }
    }else if((*p)=='$' && (*(p+1))=='\0'){
      if((*s)=='\0')      { done=1; matched=1; }
      else                { done=1; matched=0; }
    }else if((*s)=='\0'){
      if(!doing)          { done=1; matched=0; }
    }
  }
  // done
  m0=char_del(m0);
  return matched;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Allocate a list of n string slots.
 @param[in] n Input n.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `list`.
 @code{.c}
 strings* result = strings_new(n);
 @endcode
 @see print_reset()
 @else
 @brief 文字列 n 個の格納領域を確保。
 @param[in] n 入力 n。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_new(n);
 @endcode
 @see print_reset()
 @endif
 */
strings* strings_new(int n)
{
  int i;
  strings *list;
  list=(strings*)malloc(sizeof(strings));
  list->id=__strings_obj_id++;
  if(n>0){
    list->n=n;
    list->str=(char**)malloc(sizeof(char*)*(list->n));
    for(i=0; i<list->n; i++){ list->str[i]=NULL; }
  }else{
    list->n=0;
    list->str=NULL;
  }
#ifdef DEBUG
  print_dark_gray();
  printf("strings_new id=%010d n=%d",list->id,list->n);
  print_reset();
  printf("\n");
#endif
  return list;
}

/**
 @if en
 @brief Build a string list from text.
 @param[in] str NUL-terminated text.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `list`.
 @code{.c}
 strings* result = strings_new_str(str, skip);
 @endcode
 @see strings_new(), strings_size(), strings_item_set()
 @else
 @brief 文字列からリストを生成。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_new_str(str, skip);
 @endcode
 @see strings_new(), strings_size(), strings_item_set()
 @endif
 */
strings* strings_new_str(char *str[], char *skip)
{
  int i;
  strings *list;
  for(i=0; str[i]!=NULL; i++) ;
  list=strings_new(i);
  for(i=0; i<strings_size(list); i++){ strings_item_set(list,i,str[i],skip); }
  return list;
}

/**
 @if en
 @brief Duplicate a string list.
 @param[in] src Input src.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `NULL`, `list`.
 @code{.c}
 strings* result = strings_new_clone(src);
 @endcode
 @see strings_new(), strings_size(), strings_item_set(), strings_at()
 @else
 @brief 文字列リストを複製。
 @param[in] src 入力 src。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `NULL`, `list`。
 @code{.c}
 strings* result = strings_new_clone(src);
 @endcode
 @see strings_new(), strings_size(), strings_item_set(), strings_at()
 @endif
 */
strings* strings_new_clone(strings *src)
{
  int i;
  strings *list;
  if(src==NULL){ return NULL;; }
  list=strings_new(strings_size(src));
  for(i=0; i<strings_size(list); i++){ strings_item_set(list,i,strings_at(src,i),NULL); }
  return list;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Count string slots.
 @param[in] str NUL-terminated text.
 @return Count string slots (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `0`, `str->n`.
 @code{.c}
 int result = strings_size(str);
 @endcode
 @see strings.c
 @else
 @brief 文字列の格納数を取得。
 @param[in] str NUL 終端文字列。
 @return 文字列の格納数を取得（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `0`, `str->n`。
 @code{.c}
 int result = strings_size(str);
 @endcode
 @see strings.c
 @endif
 */
int strings_size(strings *str)
{
  if(str==NULL){ return 0; }
  else         { return str->n; }
}

/**
 @if en
 @brief Borrow the string at zero-based position i.
 @param[in] str NUL-terminated text.
 @param[in] i Zero-based index.
 @return Borrowed string. Do not release it separately.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `NULL`, `str->str[i]`.
 @code{.c}
 char * result = strings_at(str, i);
 @endcode
 @see strings.c
 @else
 @brief 0 始まりの位置 i の文字列を参照。
 @param[in] str NUL 終端文字列。
 @param[in] i 0 始まりの添字。
 @return 借用文字列。単独で解放しない。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `NULL`, `str->str[i]`。
 @code{.c}
 char * result = strings_at(str, i);
 @endcode
 @see strings.c
 @endif
 */
char *strings_at(strings *str, int i)
{
  if(str==NULL){ return NULL; }
  else         { return str->str[i]; }
}


/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Release all entries and reset the length to zero.
 @param[in,out] list List to update.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_del_str(list);
 @endcode
 @see strings_size(), char_del()
 @else
 @brief 全要素を解放して長さをゼロに戻す。
 @param[in,out] list 更新対象のリスト。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_del_str(list);
 @endcode
 @see strings_size(), char_del()
 @endif
 */
void strings_del_str(strings *list)
{
  int i;
  if(list==NULL) return;
  if(list->str!=NULL){
    for(i=0; i<strings_size(list); i++){ list->str[i]=char_del(list->str[i]); }
    free(list->str);
    list->str=NULL;
    list->n=0;
  }
}

/**
 @if en
 @brief Release entries and the list itself.
 @param[in] list Ownership transferred.
 @return NULL.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `NULL`.
 @code{.c}
 strings* result = strings_del(list);
 @endcode
 @see print_reset()
 @else
 @brief 全要素とリスト本体を解放。
 @param[in] list 所有権を渡す。
 @return NULL。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `NULL`。
 @code{.c}
 strings* result = strings_del(list);
 @endcode
 @see print_reset()
 @endif
 */
strings* strings_del(strings *list)
{
  if(list==NULL) return NULL;
#ifdef DEBUG
  print_dark_gray();
  printf("strings_del id=%010d n=%d",list->id,list->n);
  print_reset();
  printf("\n");
#endif
  strings_del_str(list);
  free(list); list=NULL;
  return NULL;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Release old entries and adopt the n supplied strings.
 @param[in,out] list List to update.
 @param[in] n Input n.
 @param[in] str Ownership transferred.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_reset(list, n, str);
 @endcode
 @see strings_del_str()
 @else
 @brief 旧要素を解放して n 個の文字列を引き取る。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @param[in] str 所有権を渡す。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_reset(list, n, str);
 @endcode
 @see strings_del_str()
 @endif
 */
void strings_reset(strings *list, int n, char **str)
{
  if(list==NULL) return;
  strings_del_str(list);
  list->str=str;
  list->n=n; 
}

/**
 @if en
 @brief Change the slot count to n.
 @param[in,out] list List to update.
 @param[in] n Input n.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_resize(list, n);
 @endcode
 @see char_del(), strings_reset()
 @else
 @brief 格納数を n に変更。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_resize(list, n);
 @endcode
 @see char_del(), strings_reset()
 @endif
 */
void strings_resize(strings *list, int n)
{
  int i;
  char **str=NULL;
  if(list==NULL) return;
  if(list->n==n) return;
  str=(char**)malloc(sizeof(char*)*n);
  if(list->n<n){
    for(i=0; i<n; i++){
      if(i<(list->n)){ str[i]=list->str[i]; list->str[i]=NULL; }
      else           { str[i]=NULL; }
    }
  }else{
    for(i=0; i<list->n; i++){
      if(i<n){ str[i]=list->str[i]; list->str[i]=NULL; }
      else   { list->str[i]=char_del(list->str[i]); }
    }
  }
  strings_reset(list,n,str);
}

/////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the first matching position or −1.
 @param[in] list Input list.
 @param[in] str NUL-terminated text.
 @return Return the first matching position or −1 (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `-1`, `i`.
 @code{.c}
 int result = strings_index(list, str);
 @endcode
 @see strings.c
 @else
 @brief 一致する先頭位置を返し、なければ −1。
 @param[in] list 入力 list。
 @param[in] str NUL 終端文字列。
 @return 一致する先頭位置を返し、なければ −1（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `-1`, `i`。
 @code{.c}
 int result = strings_index(list, str);
 @endcode
 @see strings.c
 @endif
 */
int strings_index(strings *list, char *str)
{
  int i;
  if(list==NULL || (list->n)<=0 || (list->str)==NULL){ return -1; }
  for(i=0; i<list->n; i++){
    if(STR_EQ(list->str[i],str)){
      return i;
    }
  }
  return -1;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Display list contents.
 @param[in] list Input list.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_print(list);
 @endcode
 @see strings.c
 @else
 @brief リストの内容を表示。
 @param[in] list 入力 list。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_print(list);
 @endcode
 @see strings.c
 @endif
 */
void strings_print(strings *list)
{
  int i;
  if(list==NULL) {
    printf("NULL\n");
    return;
  }
  printf("{");
  for(i=0; i<list->n; i++){
    if(list->str[i]==NULL){ printf("NULL"); }
    else                  { printf("'%s'",list->str[i]); }
    if(i<list->n-1){ printf(", "); }
  }
  printf("}");  
}

/**
 @if en
 @brief Print a named string list.
 @param[in] list Input list.
 @param[in] name Display label.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_put(list, name);
 @endcode
 @see strings.c
 @else
 @brief 名前付きで文字列リストを表示。
 @param[in] list 入力 list。
 @param[in] name 表示名。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_put(list, name);
 @endcode
 @see strings.c
 @endif
 */
void strings_put(strings *list, char *name)
{
  int i;
  if(list==NULL || list->str==NULL || list->n<=0) {
    if(name!=NULL) printf("%s=",name);
    printf("NULL\n");
    return;
  }
  for(i=0; i<list->n; i++){
    if(list->str[i]==NULL){
      //      if(name==NULL) printf("NULL\n");
      //      else printf("%s[%d]=NULL\n",name,i);
    }else{
      if(name==NULL) printf("%s\n",list->str[i]);
      else printf("%s[%d]=%s\n",name,i,list->str[i]);
    }
  }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Delete the string at position n.
 @param[in,out] list List to update.
 @param[in] n Input n.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_item_del(list, n);
 @endcode
 @see char_del()
 @else
 @brief 位置 n の文字列を削除。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_item_del(list, n);
 @endcode
 @see char_del()
 @endif
 */
void strings_item_del(strings *list, int n)
{
  if(list==NULL) return;
  if(list->str==NULL) return;
  if(n<0 || n>=(list->n)) return;
  if(list->str[n]==NULL) return;
  list->str[n]=char_del(list->str[n]);
}

/**
 @if en
 @brief Store a trimmed copy at n, growing the list if necessary.
 @param[in,out] list List to update.
 @param[in] n Input n.
 @param[in] str NUL-terminated text.
 @param[in] skip Characters to skip.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_item_set(list, n, str, skip);
 @endcode
 @see strings_item_del(), strings_resize(), char_del(), char_new()
 @else
 @brief 必要時に拡張して位置 n に整形した文字列を格納。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_item_set(list, n, str, skip);
 @endcode
 @see strings_item_del(), strings_resize(), char_del(), char_new()
 @endif
 */
void strings_item_set(strings *list, int n, char *str, char *skip)
{
  if(list==NULL) return;
  if(n<0) return;
  strings_item_del(list,n);
  if((n+1)>=(list->n)){
    strings_resize(list,n+1);
  }
  list->str[n]=char_del(list->str[n]);
  list->str[n]=char_new(str,skip);
}

/**
 @if en
 @brief Replace item k with the entries of list2 and release list2.
 @param[in,out] list List to update.
 @param[in] k Input k.
 @param[in] list2 Ownership transferred.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 strings_item_replace(list, k, list2);
 @endcode
 @see strings_item_del(), strings_reset(), strings_del()
 @else
 @brief 位置 k を list2 の各要素で置き換え list2 を解放。
 @param[in,out] list 更新対象のリスト。
 @param[in] k 入力 k。
 @param[in] list2 所有権を渡す。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 strings_item_replace(list, k, list2);
 @endcode
 @see strings_item_del(), strings_reset(), strings_del()
 @endif
 */
void strings_item_replace(strings *list, int k, strings *list2)
{
  int n,i,j,l;
  char **str=NULL;
  if(list==NULL) return;
  if(list2==NULL) return;
  n=(list->n)+(list2->n);
  if(k>=0 && k<list->n){ n--; }
  str=(char**)malloc(sizeof(char*)*n);
  if(k<0){ k=-1; }
  if(k>=list->n){ k=list->n; }
  if(k<0) j=-1; else j=0;
  for(i=0,l=0; i<n; i++){
    if(j==k){
      str[i]=list2->str[l];
      list2->str[l]=NULL;
      l++;
      if(l>=list2->n && j<list->n){
	if(j>=0){ strings_item_del(list,j); }
	j++;
      }
    }else{
      str[i]=list->str[j];
      list->str[j]=NULL;
      j++;
    }
  }
  strings_reset(list,n,str);
  list2=strings_del(list2);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Split path, base name and suffix.
 @param[in] str NUL-terminated text.
 @param[in] suffix Input suffix.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `list`.
 @code{.c}
 strings* result = strings_split_path(str, suffix);
 @endcode
 @see strings_new(), char_new(), strings_del(), char_eq(), char_cat()
 @else
 @brief パス、基底名、接尾辞を分離。
 @param[in] str NUL 終端文字列。
 @param[in] suffix 入力 suffix。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_split_path(str, suffix);
 @endcode
 @see strings_new(), char_new(), strings_del(), char_eq(), char_cat()
 @endif
 */
strings* strings_split_path(char *str, char *suffix)
{
  strings *list=NULL;
  char *s=NULL,*p=NULL;
  // allocate
  list=strings_new(3);
  s=char_new(str,NULL);
  // jump to the end
  if(!s){ strings_del(list); LIBIS_FAIL(); }
  p=s+strlen(s); if(p!=s) p--;
  // search
  while((*p)!='.' && (*p)!='/' && p!=s){ p--; }
  // found suffix
  if((*p)=='.'){
    (*p)='\0'; list->str[2]=char_new(p+1,NULL);   // suffix
    // search
    while((*p)!='/' && p!=s){ p--; }
    if((*p)=='/'){
      (*p)='\0'; list->str[1]=char_new(p+1,NULL); // basename
      list->str[0]=char_new(s,NULL);              // dir
    }else{
      list->str[1]=char_new(s,NULL);   // basename
      list->str[0]=char_new("",NULL);  // dir
    }
  }else if((*p)=='/'){
    list->str[2]=char_new("",NULL);              // suffix
    (*p)='\0'; list->str[1]=char_new(p+1,NULL);  // basename
    list->str[0]=char_new(s,NULL);               // dir
  }else{
    list->str[2]=char_new("",NULL); // suffix
    list->str[1]=char_new(s,NULL);  // basename
    list->str[0]=char_new("",NULL); // dir
  }
  // check suffix
  if(suffix!=NULL && !char_eq(list->str[2],suffix)){
    list->str[1]=char_cat(list->str[1],".");
    list->str[1]=char_cat(list->str[1],list->str[2]);
    list->str[2]=char_renew(list->str[2],"",NULL);
  }
  // done
  s=char_del(s);
  return list;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Split on separators outside masked regions.
 @param[in] str NUL-terminated text.
 @param[in] sep Separator.
 @param[in] mask_begin Input mask_begin.
 @param[in] mask_end Input mask_end.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `list`.
 @code{.c}
 strings* result = strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see char_new(), str_create_mask(), char_match_any(), strings_new(), strings_item_set()
 @else
 @brief マスク範囲外の区切りで分割。
 @param[in] str NUL 終端文字列。
 @param[in] sep 区切り文字。
 @param[in] mask_begin 入力 mask_begin。
 @param[in] mask_end 入力 mask_end。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see char_new(), str_create_mask(), char_match_any(), strings_new(), strings_item_set()
 @endif
 */
strings* strings_split(char *str, char *sep, char *mask_begin, char *mask_end, char *skip)
{
  int i,len,n,flag;
  char *s,*t,*m=NULL;
  strings *list;
  // copy
  s=char_new(str,skip);
  if(!s || strlen(s)>INT_MAX){ free(s); LIBIS_FAIL(); }
  len=(int)strlen(s);
  m=str_create_mask(s,mask_begin,mask_end);
  // count tokens
  n=0; flag=0;
  for(i=0; i<len; i++){
    if(m[i]=='.' && char_match_any(s[i],sep,NULL)){ s[i]='\0'; flag=0; }
    else{ if(flag==0){ flag=1; n++; } }
  }
  // allocate list
  list=strings_new(n);
  // copy strings
  t=s;
  for(i=0; i<list->n; i++){
    while((*t)=='\0') t++;
    strings_item_set(list,i,t,skip);
    while((*t)!='\0') t++;
  }
  // free
  s=char_del(s);
  m=char_del(m);
  // done
  return list;
}

/**
 @if en
 @brief Split text according to paired delimiters.
 @param[in] str NUL-terminated text.
 @param[in] mask_begin Input mask_begin.
 @param[in] mask_end Input mask_end.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL. Return expressions include `list`.
 @code{.c}
 strings* result = strings_split_mask(str, mask_begin, mask_end, skip);
 @endcode
 @see char_new(), str_create_mask(), strings_new(), strings_item_set(), char_del()
 @else
 @brief 対の区切り記号に従って分割。
 @param[in] str NUL 終端文字列。
 @param[in] mask_begin 入力 mask_begin。
 @param[in] mask_end 入力 mask_end。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_split_mask(str, mask_begin, mask_end, skip);
 @endcode
 @see char_new(), str_create_mask(), strings_new(), strings_item_set(), char_del()
 @endif
 */
strings* strings_split_mask(char *str, char *mask_begin, char *mask_end, char *skip)
{
  int i,len,n,flag;
  char *s,*t,*m=NULL;
  strings *list;
  // copy
  s=char_new(str,skip);
  if(!s || strlen(s)>INT_MAX){ free(s); LIBIS_FAIL(); }
  len=(int)strlen(s);
  m=str_create_mask(s,mask_begin,mask_end);
  // count tokens
  n=0; flag=0;
  for(i=0; i<len; i++){
    if(m[i]=='(' || m[i]==')'){ s[i]='\0'; flag=0; }
    else{ if(flag==0){ flag=1; n++; } }
  }
  // allocate list
  list=strings_new(n);
  // copy strings
  t=s;
  for(i=0; i<list->n; i++){
    while((*t)=='\0') t++;
    strings_item_set(list,i,t,skip);
    while((*t)!='\0') t++;
  }
  // free
  s=char_del(s);
  m=char_del(m);
  // done
  return list;
}

///////////////////////////////////

/**
 @if en
 @brief Tokenize a numeric string.
 @param[in] s Input s.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `list`.
 @code{.c}
 strings* result = strings_split_number(s);
 @endcode
 @see ivec_allocate(), char_match_any(), strings_new(), strings_item_set(), ivec_free()
 @else
 @brief 数値文字列を分割。
 @param[in] s 入力 s。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `list`。
 @code{.c}
 strings* result = strings_split_number(s);
 @endcode
 @see ivec_allocate(), char_match_any(), strings_new(), strings_item_set(), ivec_free()
 @endif
 */
strings* strings_split_number(char *s)
{
  strings *list=NULL;
  int done,mode,*p,i,j,n,c,w,q;
  char *t;
  // check mode
  // メモリの長さ
  n=(int)strlen(s)+1;
  // モードの保存用
  p=ivec_allocate(n);
  // 浮動小数点数=[+-][数字][.][数字][e][+-][数字]
  // mode=0: なし
  // mode=1: 符号
  // mode=2: 整数部の数字
  // mode=3: 小数点'.'
  // mode=4: 小数部の数字
  // mode=5: 指数部の'e'
  // mode=6: 指数部の+-
  // mode=7: 指数部の数字
  for(done=0, mode=0, i=0; !done; i++){
         if(mode==0 && char_match_any(s[i],STR_SIGN,  NULL)){ mode=1; }
    else if(mode==0 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==0 && char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==1 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==1 && char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==2 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==2 && char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==2 && char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==3 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=4; }
    else if(mode==3 && char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==4 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=4; }
    else if(mode==4 && char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==5 && char_match_any(s[i],STR_SIGN,  NULL)){ mode=6; }
    else if(mode==5 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else if(mode==6 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else if(mode==7 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else                                                    { mode=0; }
    if(mode==0 && char_match_any(s[i],STR_SIGN,  NULL)){ mode=1; }
    else if(mode==0 && char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==0 && char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    if(s[i]=='\0'){ done=1; }
    p[i]=mode;
  }
  // count letters and words
  for(q=0, c=0, w=0, i=0; i<n; i++){
    // 文字数のカウント mode=1〜7
    if(p[i]>0){ c++; }
         if(p[i]>q)          { q=p[i];      }
    else if(p[i]>0 && p[i]<q){ q=p[i]; w++; }
  }
  w++;
  // split strings
  t=malloc(sizeof(char)*(c+w));
  for(i=0, j=0, q=0; i<n; i++){
    if(p[i]>q){ q=p[i]; }
    else if(p[i]>0 && p[i]<q){ q=p[i]; t[j++]='\0'; }

    if(p[i]>0){ t[j++]=s[i]; }
    else if(s[i]=='\0'){ t[j++]='\0'; }
  }
  // allocate list
  list=strings_new(w);
  i=0; j=0;
  if(t[i]!='\0'){
    strings_item_set(list,j,&t[i],NULL);
    j++;
  }
  for(i=0, q=0; i<c+w; i++){
    if(t[i]=='\0'){ q=1; }
    if(t[i]!='\0' && q){
      strings_item_set(list,j,&t[i],NULL);
      j++;
      q=0;
    }
  }
  // free
  p=ivec_free(p);
  free(t);
  // done
  return list;
}

///////////////////////////////////


/**
 @if en
 @brief Compare two string lists.
 @param[in] f Input f.
 @param[in] g Input g.
 @return Compare two string lists (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `value`, `-1`, `+1`, `0`.
 @code{.c}
 int result = strings_cmp(f, g);
 @endcode
 @see char_cmp()
 @else
 @brief 二つの文字列リストを比較。
 @param[in] f 入力 f。
 @param[in] g 入力 g。
 @return 二つの文字列リストを比較（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `value`, `-1`, `+1`, `0`。
 @code{.c}
 int result = strings_cmp(f, g);
 @endcode
 @see char_cmp()
 @endif
 */
int strings_cmp(strings *f, strings *g)
{
  int i,value;
  for(i=0; i<MIN2(f->n,g->n); i++){
    value=char_cmp(f->str[i],g->str[i]);
    if(value){ return value; }
  }
  if     (f->n < g->n){ return -1; }
  else if(f->n > g->n){ return +1; }
  else                { return  0; }
}

///////////////////////////////////

/**
 @if en
 @brief Parse interval components as strings.
 @param[in] str NUL-terminated text.
 @return Owned result if non-NULL. Release with strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `c`.
 @code{.c}
 strings * result = strings_split_str_to_irmulti(str);
 @endcode
 @see strings_new(), strings_split(), strings_size(), strings_at(), strings_item_set()
 @else
 @brief 区間の各成分を文字列に分解。
 @param[in] str NUL 終端文字列。
 @return 非 NULL の結果は strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `c`。
 @code{.c}
 strings * result = strings_split_str_to_irmulti(str);
 @endcode
 @see strings_new(), strings_split(), strings_size(), strings_at(), strings_item_set()
 @endif
 */
strings *strings_split_str_to_irmulti(char *str)
{
  int i;
  strings *a=NULL,*b=NULL,*c=NULL;
  c=strings_new(4);
  a=strings_split(str,", ",NULL,NULL,"()[] \n\t");  
  if(strings_size(a)>=1 && strings_at(a,0)!=NULL){    
    if(STR_EQ(strings_at(a,0),"i")){ strings_item_set(a,0,"1i","()[] \n\t"); }
    b=strings_split_number(strings_at(a,0));
    if(strings_size(b)>=1 && strings_at(b,0)!=NULL){ strings_item_set(c,0,strings_at(b,0),"()[] \n\t"); }
    if(strings_size(b)>=2 && strings_at(b,1)!=NULL){ strings_item_set(c,1,strings_at(b,1),"()[] \n\t"); }
    b=strings_del(b);
    if(str_has_any_char(strings_at(a,0),"iIjJ") && strings_at(c,0)!=NULL && strings_at(c,1)==NULL){
      strings_item_set(c,1,strings_at(c,0),"()[] \n\t");
      strings_item_del(c,0);
    }    
  }
  if(strings_size(a)>=2 && strings_at(a,1)!=NULL){
    if(STR_EQ(strings_at(a,1),"i")){ strings_item_set(a,1,"1i","()[] \n\t"); }
    b=strings_split_number(strings_at(a,1));
    if(strings_size(b)>=1 && strings_at(b,0)!=NULL){ strings_item_set(c,2,strings_at(b,0),"()[] \n\t"); }
    if(strings_size(b)>=2 && strings_at(b,1)!=NULL){ strings_item_set(c,3,strings_at(b,1),"()[] \n\t"); }
    b=strings_del(b);
    if(str_has_any_char(strings_at(a,1),"iIjJ") && strings_at(c,2)!=NULL && strings_at(c,3)==NULL){
      strings_item_set(c,3,strings_at(c,2),"()[] \n\t");
      strings_item_del(c,2);
    }    
  }
  for(i=0; i<4; i++){
    if(strings_at(c,i)!=NULL && STR_EQ(strings_at(c,i),"+")){ strings_item_set(c,i,"1","()[] \n\t"); }
    if(strings_at(c,i)!=NULL && STR_EQ(strings_at(c,i),"-")){ strings_item_set(c,i,"-1","()[] \n\t"); }
  }
  if(strings_at(c,0)!=NULL && strings_at(c,1)==NULL){ strings_item_set(c,1,"0","()[] \n\t"); }
  if(strings_at(c,2)!=NULL && strings_at(c,3)==NULL){ strings_item_set(c,3,"0","()[] \n\t"); }
  if(strings_at(c,0)==NULL && strings_at(c,1)!=NULL){ strings_item_set(c,0,"0","()[] \n\t"); }
  if(strings_at(c,2)==NULL && strings_at(c,3)!=NULL){ strings_item_set(c,2,"0","()[] \n\t"); }
  a=strings_del(a);
  return c;
}


//EOF
