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
 @details The setting is local to the calling thread. Pass NULL to remove its callback.
 @code{.c}
 libis_error_handler result = libis_set_error_handler(handler);
 @endcode
 @see strings.c
 @else
 @brief 致命的エラーの処理関数を交換して旧設定を返す。
 @param[in] handler 入力 handler。
 @return 変更前の処理関数。
 @details 呼び出したスレッドだけに適用する。NULL を渡すと登録を解除する。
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
 @details If the calling thread has no callback or it returns, write the function name and line to stderr and exit with EXIT_FAILURE.
 @code{.c}
 libis_fatal(function, line);
 @endcode
 @see strings.c
 @else
 @brief 登録関数を呼び、復帰した場合は失敗終了。
 @param[in] function 入力 function。
 @param[in] line 入力 line。
 @details 呼出スレッドで未登録の場合または登録関数が復帰した場合は、関数名と行番号を標準エラー出力に書き、EXIT_FAILURE で終了する。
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
 @return Owned result if non-NULL. Release with libis_char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 char * result = libis_char_new(str, skip);
 @endcode
 @see libis_char_match_any()
 @else
 @brief skip の文字を端から取り除いて文字列を複製。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 char * result = libis_char_new(str, skip);
 @endcode
 @see libis_char_match_any()
 @endif
 */
char *libis_char_new(char *str, char *skip)
{
  size_t len;
  char *p=NULL;
  if(str==NULL){
    p=NULL;
  }else{
    while(libis_char_match_any(*str,skip,NULL)){ str++; }
    len=strlen(str);
    while(len>0 && libis_char_match_any(*(str+len-1),skip,NULL)){ len--; }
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
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 char * result = libis_char_del(p);
 @endcode
 @see strings.c
 @else
 @brief 文字列を解放して NULL を返す。
 @param[in] p 所有権を渡す。
 @return NULL。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 char * result = libis_char_del(p);
 @endcode
 @see strings.c
 @endif
 */
char *libis_char_del(char *p)
{
  if(p!=NULL){ free(p); }
  return NULL;
}

////////////////////////////////////////////////

/**
 @if en
 @brief Duplicate a NUL-terminated string.
 @param[in] str NUL-terminated text.
 @return Owned result if non-NULL. Release with libis_char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 char * result = libis_char_clone(str);
 @endcode
 @see strings.c
 @else
 @brief NUL 終端文字列を複製。
 @param[in] str NUL 終端文字列。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 char * result = libis_char_clone(str);
 @endcode
 @see strings.c
 @endif
 */
char *libis_char_clone(char *str)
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
 @brief Copy and trim str before releasing old_str.
 @param[in] old_str Ownership transferred.
 @param[in] str NUL-terminated text.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with libis_char_del().
 @details str and skip may refer to parts of old_str.
 @code{.c}
 char * result = libis_char_renew(old_str, str, skip);
 @endcode
 @see libis_char_del()
 @else
 @brief 両端を整えた文字列を複製してから旧文字列を解放。
 @param[in] old_str 所有権を渡す。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details str と skip は old_str の一部でもよい。
 @code{.c}
 char * result = libis_char_renew(old_str, str, skip);
 @endcode
 @see libis_char_del()
 @endif
 */
char *libis_char_renew(char *old_str, char *str, char *skip)
{
  char *copy=libis_char_new(str,skip);
  libis_char_del(old_str);
  return copy;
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
 @return Owned result if non-NULL. Release with libis_char_del().
 @details Format at most 10000 bytes before trimming. A formatting error or longer result triggers LIBIS_FAIL.
 @code{.c}
 char * result = libis_char_renew_sprintf(old, skip, "%s", "data.bin");
 @endcode
 @see libis_char_del()
 @else
 @brief 書式から置換文字列を作り旧文字列を解放。
 @param[in] old 所有権を渡す。
 @param[in] skip 読み飛ばす文字。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details 両端を整える前の書式展開結果は 10000 バイトまで。書式展開の失敗や上限超過時は LIBIS_FAIL を呼ぶ。
 @code{.c}
 char * result = libis_char_renew_sprintf(old, skip, "%s", "data.bin");
 @endcode
 @see libis_char_del()
 @endif
 */
char *libis_char_renew_sprintf(char *old, char *skip, char* fmt, ...)
{
  char buf[CHAR_RENEW_SPRINTF_BUF+1];
  va_list argp;
  va_start(argp,fmt);
  LIBIS_VFORMAT(buf,fmt,argp);
  return libis_char_renew(old,buf,skip);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Append text and release the original buffer.
 @param[in] str_old Ownership transferred.
 @param[in] str_append Input str_append.
 @return Owned result if non-NULL. Release with libis_char_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 char * result = libis_char_cat(str_old, str_append);
 @endcode
 @see libis_char_del()
 @else
 @brief 末尾に文字列を連結して旧領域を解放。
 @param[in] str_old 所有権を渡す。
 @param[in] str_append 入力 str_append。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 char * result = libis_char_cat(str_old, str_append);
 @endcode
 @see libis_char_del()
 @endif
 */
char *libis_char_cat(char *str_old, char *str_append)
{
  char *str_new=NULL;
  size_t a=strlen(str_old),b=strlen(str_append);
  if(a>(size_t)-1-b-1) LIBIS_FAIL();
  str_new=malloc(a+b+1);
  if(!str_new) LIBIS_FAIL();
  memcpy(str_new,str_old,a);
  memcpy(str_new+a,str_append,b+1);
  str_old=libis_char_del(str_old);
  return str_new;
}

////////////////////////////////////////////////


/**
 @if en
 @brief Compare two strings.
 @param[in] a Input a.
 @param[in] b Input b.
 @return Negative, zero or positive according to lexical order. NULL sorts first and equals NULL.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_char_cmp(a, b);
 @endcode
 @see strings.c
 @else
 @brief 二つの文字列を比較。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @return 辞書順で負、0、正を返す。NULL 同士は等しく、文字列より前に並ぶ。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_char_cmp(a, b);
 @endcode
 @see strings.c
 @endif
 */
int libis_char_cmp(char *a, char *b)
{
  if(a==NULL && b==NULL){ return 0; } // a=b
  if(a==NULL){ return -1; }           // a<b
  if(b==NULL){ return +1; }           // a>b
  return strcmp(a,b);
}

/**
 @if en
 @brief Test string equality.
 @param[in] a Input a.
 @param[in] b Input b.
 @return 1 for a match, 0 otherwise.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_char_eq(a, b);
 @endcode
 @see strings.c
 @else
 @brief 文字列の一致を判定。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @return 一致すれば 1、それ以外は 0。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_char_eq(a, b);
 @endcode
 @see strings.c
 @endif
 */
int libis_char_eq(char *a, char *b)
{
  return libis_char_cmp(a,b)==0;
}


////////////////////////////////////////////////////////

/**
 @if en
 @brief Find the first occurrence of c and optionally report its offset.
 @param[in] c Input c.
 @param[in] str NUL-terminated text.
 @param[out] pos Optional output for the first zero-based offset or the length if absent. Unchanged if str is NULL.
 @return 1 if c is found before the terminating NUL, otherwise 0.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_char_match_any(c, str, pos);
 @endcode
 @see strings.c
 @else
 @brief c が最初に現れる位置を検索し必要なら位置を返す。
 @param[in] c 入力 c。
 @param[in] str NUL 終端文字列。
 @param[out] pos 最初の位置（0 始まり）。見つからなければ文字列長。str が NULL なら変更しない。省略時は NULL。
 @return 終端 NUL より前に c があれば 1、なければ 0。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_char_match_any(c, str, pos);
 @endcode
 @see strings.c
 @endif
 */
int libis_char_match_any(char c, char *str, int *pos)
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
 @return 1 for a match, 0 otherwise.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_str_has_any_char(s, c);
 @endcode
 @see libis_char_match_any()
 @else
 @brief 指定文字集合のいずれかを含むか判定。
 @param[in] s 入力 s。
 @param[in] c 入力 c。
 @return 一致すれば 1、それ以外は 0。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_str_has_any_char(s, c);
 @endcode
 @see libis_char_match_any()
 @endif
 */
int libis_str_has_any_char(char *s, char *c)
{
  int ret=0;
  if(s==NULL || c==NULL){ return 0; }
  while(ret==0 && (*s)!='\0'){
    if(libis_char_match_any((*s),c,NULL)){ ret=1; }
    s++;
  }
  return ret;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Build a mask for paired delimiters.
 @param[in] s Input s.
 @param[in] mask_begin Opening characters, or NULL to disable masking.
 @param[in] mask_end Closing characters in matching order, at least as many as the opening characters.
 @return Owned result if non-NULL. Release with libis_char_del().
 @details Each output byte is a dot outside, a parenthesis at the outer boundary or an asterisk inside, including nested pairs. An unmatched opening masks the remaining bytes.
 @code{.c}
 char * result = libis_str_create_mask(s, mask_begin, mask_end);
 @endcode
 @see libis_char_match_any(), libis_char_del()
 @else
 @brief 対になる区切り記号のマスクを生成。
 @param[in] s 入力 s。
 @param[in] mask_begin 開始文字の集合。マスクしない場合は NULL。
 @param[in] mask_end 開始文字に対応する順に並べた終了文字。開始文字以上の個数が必要。
 @return 非 NULL の結果は libis_char_del() で解放する。
 @details 外側をピリオド、最外の境界を左右の丸括弧、入れ子を含む内部をアスタリスクで示す。対応する終了文字がなければ残りをすべてマスクする。
 @code{.c}
 char * result = libis_str_create_mask(s, mask_begin, mask_end);
 @endcode
 @see libis_char_match_any(), libis_char_del()
 @endif
 */
char *libis_str_create_mask(char *s, char *mask_begin, char *mask_end)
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
    if(libis_char_match_any(s[i],mask_begin,&k)){
      m[2*count]=mask_end[k]; m[2*count+1]='\0';
      if(count==0) mask[i]='('; else mask[i]='*';
      count++;
    }else if(count>0 && libis_char_match_any(s[i],m+2*(count-1),&k)){
      count--;
      if(count==0) mask[i]=')'; else mask[i]='*';
    }else if(count>0){
      mask[i]='*';
    }else{
      mask[i]='.';
    }
  }
  mask[n]='\0';
  m=libis_char_del(m);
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
 @brief Match a pattern respecting masked regions. Empty patterns and repeated anchors fail.
 @param[in] s Input s.
 @param[in] p0 Pattern. Use ^ at the start and $ at the end to anchor it. Suffixes ?, + and * mean optional, one or more and zero or more.
 @param[in] mask_begin Opening characters, or NULL to disable masking.
 @param[in] mask_end Closing characters in matching order, at least as many as the opening characters.
 @return 1 for a match, 0 otherwise.
 @details Use `%s %p %d %a %A %I` for space/tab/newline, sign, digit, lowercase letter, letter and identifier character (ASCII letters, digits or underscore). Use `%( %m %)` for mask boundaries and interior. Escape literal operators as `%^ %? %+ %*`.
 @code{.c}
 int result = libis_str_match(s, p0, mask_begin, mask_end);
 @endcode
 @see libis_str_create_mask()
 @else
 @brief マスク領域を考慮してパターンを照合。空のパターンと先頭指定の繰り返しは不一致。
 @param[in] s 入力 s。
 @param[in] p0 パターン。先頭の ^ と末尾の $ は位置を指定する。後置の ? は 0 または 1 回、+ は 1 回以上、* は 0 回以上を表す。
 @param[in] mask_begin 開始文字の集合。マスクしない場合は NULL。
 @param[in] mask_end 開始文字に対応する順に並べた終了文字。開始文字以上の個数が必要。
 @return 一致すれば 1、それ以外は 0。
 @details `%s %p %d %a %A %I` は順に空白・タブ・改行のいずれか、符号、数字、英小文字、英字、識別子の 1 文字（英数字または下線）を表す。`%( %m %)` はマスクの開始・内部・終了を表す。演算子自体は `%^ %? %+ %*` と書く。
 @code{.c}
 int result = libis_str_match(s, p0, mask_begin, mask_end);
 @endcode
 @see libis_str_create_mask()
 @endif
 */
int libis_str_match(char *s, char *p0, char *mask_begin, char *mask_end)
{
  if(!s || !p0 || !*p0) return 0;
  const char *p=p0;
  int anchored=(*p=='^');
  if(anchored) p++;
  size_t n=strlen(s);
  char *mask=libis_str_create_mask(s,mask_begin,mask_end);
  unsigned char *ends=calloc(n+1,1);
  if(!ends){ free(mask); LIBIS_FAIL(); }
  /* ends[i] means that the pattern prefix can finish just before s[i].
     An unanchored pattern can start at any offset, including overlaps. */
  if(anchored) ends[0]=1;
  else memset(ends,1,n+1);
  int result=0;
  while(*p){
    if(*p=='$' && !p[1]){ result=ends[n]; goto done; }
    if(*p=='^' || *p=='*' || *p=='+' || *p=='?') goto done;
    int escaped=*p=='%' && p[1] && strchr("^?+*spdaAI()m",p[1]);
    if(escaped) p++;
    char token=*p++;
    int optional=(*p=='?' || *p=='*');
    int repeat=(*p=='+' || *p=='*');
    if(optional || repeat) p++;
    unsigned char previous=ends[0];
    if(!optional) ends[0]=0;
    for(size_t i=0;i<n;i++){
      unsigned char next=ends[i+1];
      int match=0;
      if(escaped && token=='m') match=mask[i]=='*';
      else if(escaped && (token=='(' || token==')')) match=mask[i]==token;
      else if(mask[i]!='*'){
        const char *set=NULL;
        if(escaped){
          switch(token){
          case 's': set=" \t\n"; break;
          case 'p': set=STR_SIGN; break;
          case 'd': set=STR_DIGITS; break;
          case 'a': set=STR_ALPHA; break;
          case 'A': set=STR_ALPHA_ALL; break;
          case 'I': set=STR_IDENT; break;
          }
        }
        match=set ? strchr(set,s[i])!=NULL : s[i]==token;
      }
      /* Consume once from the previous prefix or extend this repetition.
         For ? and * also retain matches that consume no character. */
      ends[i+1]=(optional && next) || (match && (previous || (repeat && ends[i])));
      previous=next;
    }
  }
  result=memchr(ends,1,n+1)!=NULL;
done:
  free(ends);
  free(mask);
  return result;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Allocate a list of n string slots.
 @param[in] n Input n.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings* result = libis_strings_new(n);
 @endcode
 @see libis_print_reset()
 @else
 @brief 文字列 n 個の格納領域を確保。
 @param[in] n 入力 n。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings* result = libis_strings_new(n);
 @endcode
 @see libis_print_reset()
 @endif
 */
strings* libis_strings_new(int n)
{
  int i;
  strings *list;
  list=(strings*)malloc(sizeof(strings));
  if(!list) LIBIS_FAIL();
  list->id=__strings_obj_id++;
  if(n>0){
    list->n=n;
    list->str=calloc((size_t)n,sizeof *list->str);
    if(!list->str){ free(list); LIBIS_FAIL(); }
    for(i=0; i<list->n; i++){ list->str[i]=NULL; }
  }else{
    list->n=0;
    list->str=NULL;
  }
#ifdef DEBUG
  libis_print_dark_gray();
  printf("libis_strings_new id=%010d n=%d",list->id,list->n);
  libis_print_reset();
  printf("\n");
#endif
  return list;
}

/**
 @if en
 @brief Build a string list from text.
 @param[in] str String array terminated by a NULL pointer.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings* result = libis_strings_new_str(str, skip);
 @endcode
 @see libis_strings_new(), libis_strings_size(), libis_strings_item_set()
 @else
 @brief 文字列からリストを生成。
 @param[in] str 末尾に NULL ポインタを置いた文字列配列。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings* result = libis_strings_new_str(str, skip);
 @endcode
 @see libis_strings_new(), libis_strings_size(), libis_strings_item_set()
 @endif
 */
strings* libis_strings_new_str(char *str[], char *skip)
{
  int i;
  strings *list;
  for(i=0; str[i]!=NULL; i++) ;
  list=libis_strings_new(i);
  for(i=0; i<libis_strings_size(list); i++){ libis_strings_item_set(list,i,str[i],skip); }
  return list;
}

/**
 @if en
 @brief Duplicate a string list.
 @param[in] src Input src.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings* result = libis_strings_new_clone(src);
 @endcode
 @see libis_strings_new(), libis_strings_size(), libis_strings_item_set(), libis_strings_at()
 @else
 @brief 文字列リストを複製。
 @param[in] src 入力 src。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings* result = libis_strings_new_clone(src);
 @endcode
 @see libis_strings_new(), libis_strings_size(), libis_strings_item_set(), libis_strings_at()
 @endif
 */
strings* libis_strings_new_clone(strings *src)
{
  int i;
  strings *list;
  if(src==NULL){ return NULL; }
  list=libis_strings_new(libis_strings_size(src));
  for(i=0; i<libis_strings_size(list); i++){ libis_strings_item_set(list,i,libis_strings_at(src,i),NULL); }
  return list;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Count string slots.
 @param[in] str String list, or NULL.
 @return Slot count, or zero for a NULL list.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_strings_size(str);
 @endcode
 @see strings.c
 @else
 @brief 文字列の格納数を取得。
 @param[in] str 文字列リストまたは NULL。
 @return 格納位置の数。リストが NULL なら 0。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_strings_size(str);
 @endcode
 @see strings.c
 @endif
 */
int libis_strings_size(strings *str)
{
  if(str==NULL){ return 0; }
  else         { return str->n; }
}

/**
 @if en
 @brief Borrow the string at zero-based position i, or return NULL outside the list.
 @param[in] str String list, or NULL.
 @param[in] i Zero-based index.
 @return Borrowed string. Do not release it separately.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 char * result = libis_strings_at(str, i);
 @endcode
 @see strings.c
 @else
 @brief 0 始まりの位置 i の文字列を参照。範囲外なら NULL。
 @param[in] str 文字列リストまたは NULL。
 @param[in] i 0 始まりの添字。
 @return 借用文字列。単独で解放しない。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 char * result = libis_strings_at(str, i);
 @endcode
 @see strings.c
 @endif
 */
char *libis_strings_at(strings *str, int i)
{
  if(!str || i<0 || i>=str->n) return NULL;
  return str->str[i];
}


/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Release all entries and reset the length to zero.
 @param[in,out] list List to update.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 libis_strings_del_str(list);
 @endcode
 @see libis_strings_size(), libis_char_del()
 @else
 @brief 全要素を解放して長さをゼロに戻す。
 @param[in,out] list 更新対象のリスト。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_del_str(list);
 @endcode
 @see libis_strings_size(), libis_char_del()
 @endif
 */
void libis_strings_del_str(strings *list)
{
  int i;
  if(list==NULL) return;
  if(list->str!=NULL){
    for(i=0; i<libis_strings_size(list); i++){ list->str[i]=libis_char_del(list->str[i]); }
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
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings* result = libis_strings_del(list);
 @endcode
 @see libis_print_reset()
 @else
 @brief 全要素とリスト本体を解放。
 @param[in] list 所有権を渡す。
 @return NULL。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings* result = libis_strings_del(list);
 @endcode
 @see libis_print_reset()
 @endif
 */
strings* libis_strings_del(strings *list)
{
  if(list==NULL) return NULL;
#ifdef DEBUG
  libis_print_dark_gray();
  printf("libis_strings_del id=%010d n=%d",list->id,list->n);
  libis_print_reset();
  printf("\n");
#endif
  libis_strings_del_str(list);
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
 libis_strings_reset(list, n, str);
 @endcode
 @see libis_strings_del_str()
 @else
 @brief 旧要素を解放して n 個の文字列を引き取る。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @param[in] str 所有権を渡す。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_reset(list, n, str);
 @endcode
 @see libis_strings_del_str()
 @endif
 */
void libis_strings_reset(strings *list, int n, char **str)
{
  if(!list) return;
  if(n<0 || (n && !str)) LIBIS_FAIL();
  if(list->str==str){
    if(n!=list->n) LIBIS_FAIL();
    return;
  }
  libis_strings_del_str(list);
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
 libis_strings_resize(list, n);
 @endcode
 @see libis_char_del(), libis_strings_reset()
 @else
 @brief 格納数を n に変更。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_resize(list, n);
 @endcode
 @see libis_char_del(), libis_strings_reset()
 @endif
 */
void libis_strings_resize(strings *list, int n)
{
  if(!list || list->n==n) return;
  if(n<0) LIBIS_FAIL();
  char **slots=n ? calloc((size_t)n,sizeof *slots) : NULL;
  if(n && !slots) LIBIS_FAIL();
  for(int i=0;i<n && i<list->n;i++){
    slots[i]=list->str[i];
    list->str[i]=NULL;
  }
  libis_strings_reset(list,n,slots);
}

/////////////////////////////////////////////////////////

/**
 @if en
 @brief Skip empty slots and return the first matching position or −1.
 @param[in] list Input list.
 @param[in] str NUL-terminated text.
 @return Return the first matching position or −1 (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_strings_index(list, str);
 @endcode
 @see strings.c
 @else
 @brief 未設定の要素を飛ばし、一致する先頭位置を返す。なければ −1。
 @param[in] list 入力 list。
 @param[in] str NUL 終端文字列。
 @return 一致する先頭位置を返し、なければ −1（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_strings_index(list, str);
 @endcode
 @see strings.c
 @endif
 */
int libis_strings_index(strings *list, char *str)
{
  int i;
  if(list==NULL || (list->n)<=0 || (list->str)==NULL){ return -1; }
  for(i=0; i<list->n; i++){
    if(list->str[i] && str && STR_EQ(list->str[i],str)){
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
 libis_strings_print(list);
 @endcode
 @see strings.c
 @else
 @brief リストの内容を表示。
 @param[in] list 入力 list。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_print(list);
 @endcode
 @see strings.c
 @endif
 */
void libis_strings_print(strings *list)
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
 libis_strings_put(list, name);
 @endcode
 @see strings.c
 @else
 @brief 名前付きで文字列リストを表示。
 @param[in] list 入力 list。
 @param[in] name 表示名。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_put(list, name);
 @endcode
 @see strings.c
 @endif
 */
void libis_strings_put(strings *list, char *name)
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
 @brief Release the string at n without shifting entries or changing the list size.
 @param[in,out] list List to update.
 @param[in] n Input n.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 libis_strings_item_del(list, n);
 @endcode
 @see libis_char_del()
 @else
 @brief 位置 n の文字列を解放し、リストの長さとほかの要素の位置を保つ。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_item_del(list, n);
 @endcode
 @see libis_char_del()
 @endif
 */
void libis_strings_item_del(strings *list, int n)
{
  if(list==NULL) return;
  if(list->str==NULL) return;
  if(n<0 || n>=(list->n)) return;
  if(list->str[n]==NULL) return;
  list->str[n]=libis_char_del(list->str[n]);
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
 libis_strings_item_set(list, n, str, skip);
 @endcode
 @see libis_strings_resize(), libis_char_renew()
 @else
 @brief 必要時に拡張して位置 n に整形した文字列を格納。
 @param[in,out] list 更新対象のリスト。
 @param[in] n 入力 n。
 @param[in] str NUL 終端文字列。
 @param[in] skip 読み飛ばす文字。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_item_set(list, n, str, skip);
 @endcode
 @see libis_strings_resize(), libis_char_renew()
 @endif
 */
void libis_strings_item_set(strings *list, int n, char *str, char *skip)
{
  if(!list || n<0) return;
  if(n==INT_MAX) LIBIS_FAIL();
  if(n>=list->n) libis_strings_resize(list,n+1);
  list->str[n]=libis_char_renew(list->str[n],str,skip);
}

/**
 @if en
 @brief Replace slot k and consume list2. An empty list deletes that slot. Negative k prepends, k beyond the last slot appends. Self-replacement does nothing.
 @param[in,out] list List to update.
 @param[in] k Input k.
 @param[in] list2 Ownership transferred.
 @details Use valid inputs and distinct writable storage. No floating-point rounding. No return value.
 @code{.c}
 libis_strings_item_replace(list, k, list2);
 @endcode
 @see libis_char_del(), libis_strings_del()
 @else
 @brief 位置 k を list2 の各要素で置き換え list2 を解放。空なら位置 k を削除。負の k は先頭、末尾を超える k は末尾に挿入。同一リストなら何もしない。
 @param[in,out] list 更新対象のリスト。
 @param[in] k 入力 k。
 @param[in] list2 所有権を渡す。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り値なし。
 @code{.c}
 libis_strings_item_replace(list, k, list2);
 @endcode
 @see libis_char_del(), libis_strings_del()
 @endif
 */
void libis_strings_item_replace(strings *list, int k, strings *list2)
{
  if(!list || !list2 || list==list2) return;
  int remove=(k>=0 && k<list->n);
  int start=k<0 ? 0 : (k>list->n ? list->n : k);
  int retained=list->n-remove;
  if(list2->n>INT_MAX-retained) LIBIS_FAIL();
  int n=retained+list2->n;
  char **slots=n ? calloc((size_t)n,sizeof *slots) : NULL;
  if(n && !slots) LIBIS_FAIL();
  int j=0;
  for(int i=0;i<start;i++) slots[j++]=list->str[i];
  for(int i=0;i<list2->n;i++) slots[j++]=list2->str[i];
  for(int i=start+remove;i<list->n;i++) slots[j++]=list->str[i];
  if(remove) libis_char_del(list->str[start]);
  free(list->str);
  list->str=slots;
  list->n=n;
  free(list2->str);
  list2->str=NULL;
  list2->n=0;
  libis_strings_del(list2);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Split path, base name and suffix. Keep a nonmatching extension in the base name.
 @param[in] str NUL-terminated text.
 @param[in] suffix Input suffix.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 strings* result = libis_strings_split_path(str, suffix);
 @endcode
 @see libis_strings_new(), libis_char_new(), libis_strings_del(), libis_char_eq(), libis_char_cat()
 @else
 @brief パス、基底名、接尾辞を分離。指定と異なる拡張子は基底名に残す。
 @param[in] str NUL 終端文字列。
 @param[in] suffix 入力 suffix。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 strings* result = libis_strings_split_path(str, suffix);
 @endcode
 @see libis_strings_new(), libis_char_new(), libis_strings_del(), libis_char_eq(), libis_char_cat()
 @endif
 */
strings* libis_strings_split_path(char *str, char *suffix)
{
  strings *list=NULL;
  char *s=NULL,*p=NULL;
  // allocate
  list=libis_strings_new(3);
  s=libis_char_new(str,NULL);
  // jump to the end
  if(!s){ libis_strings_del(list); LIBIS_FAIL(); }
  p=s+strlen(s); if(p!=s) p--;
  // search
  while((*p)!='.' && (*p)!='/' && p!=s){ p--; }
  // found suffix
  int has_suffix=(*p=='.');
  if(has_suffix){
    (*p)='\0'; list->str[2]=libis_char_new(p+1,NULL);   // suffix
    // search
    while((*p)!='/' && p!=s){ p--; }
    if((*p)=='/'){
      (*p)='\0'; list->str[1]=libis_char_new(p+1,NULL); // basename
      list->str[0]=libis_char_new(s,NULL);              // dir
    }else{
      list->str[1]=libis_char_new(s,NULL);   // basename
      list->str[0]=libis_char_new("",NULL);  // dir
    }
  }else if((*p)=='/'){
    list->str[2]=libis_char_new("",NULL);              // suffix
    (*p)='\0'; list->str[1]=libis_char_new(p+1,NULL);  // basename
    list->str[0]=libis_char_new(s,NULL);               // dir
  }else{
    list->str[2]=libis_char_new("",NULL); // suffix
    list->str[1]=libis_char_new(s,NULL);  // basename
    list->str[0]=libis_char_new("",NULL); // dir
  }
  // check suffix
  if(has_suffix && suffix!=NULL && !libis_char_eq(list->str[2],suffix)){
    list->str[1]=libis_char_cat(list->str[1],".");
    list->str[1]=libis_char_cat(list->str[1],list->str[2]);
    list->str[2]=libis_char_renew(list->str[2],"",NULL);
  }
  // done
  s=libis_char_del(s);
  return list;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Split at any separator outside masked regions, omitting empty fields between consecutive separators.
 @param[in] str NUL-terminated text.
 @param[in] sep Separator.
 @param[in] mask_begin Opening characters, or NULL to disable masking.
 @param[in] mask_end Closing characters in matching order, at least as many as the opening characters.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 strings* result = libis_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see libis_char_new(), libis_str_create_mask(), libis_char_match_any(), libis_strings_new(), libis_strings_item_set()
 @else
 @brief マスク範囲外で区切り文字のいずれかにより分割し、連続する区切りの間の空要素は省く。
 @param[in] str NUL 終端文字列。
 @param[in] sep 区切り文字。
 @param[in] mask_begin 開始文字の集合。マスクしない場合は NULL。
 @param[in] mask_end 開始文字に対応する順に並べた終了文字。開始文字以上の個数が必要。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 strings* result = libis_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see libis_char_new(), libis_str_create_mask(), libis_char_match_any(), libis_strings_new(), libis_strings_item_set()
 @endif
 */
strings* libis_strings_split(char *str, char *sep, char *mask_begin, char *mask_end, char *skip)
{
  int i,len,n,flag;
  char *s,*t,*m=NULL;
  strings *list;
  // copy
  s=libis_char_new(str,skip);
  if(!s || strlen(s)>INT_MAX){ free(s); LIBIS_FAIL(); }
  len=(int)strlen(s);
  m=libis_str_create_mask(s,mask_begin,mask_end);
  // count tokens
  n=0; flag=0;
  for(i=0; i<len; i++){
    if(m[i]=='.' && libis_char_match_any(s[i],sep,NULL)){ s[i]='\0'; flag=0; }
    else{ if(flag==0){ flag=1; n++; } }
  }
  // allocate list
  list=libis_strings_new(n);
  // copy strings
  t=s;
  for(i=0; i<list->n; i++){
    while((*t)=='\0') t++;
    libis_strings_item_set(list,i,t,skip);
    while((*t)!='\0') t++;
  }
  // free
  s=libis_char_del(s);
  m=libis_char_del(m);
  // done
  return list;
}

/**
 @if en
 @brief Split at outer mask delimiters, discarding those delimiters but keeping nested ones.
 @param[in] str NUL-terminated text.
 @param[in] mask_begin Opening characters, or NULL to disable masking.
 @param[in] mask_end Closing characters in matching order, at least as many as the opening characters.
 @param[in] skip Characters to skip.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 strings* result = libis_strings_split_mask(str, mask_begin, mask_end, skip);
 @endcode
 @see libis_char_new(), libis_str_create_mask(), libis_strings_new(), libis_strings_item_set(), libis_char_del()
 @else
 @brief 最外のマスク境界で分割して境界文字を除き、入れ子の区切り文字は残す。
 @param[in] str NUL 終端文字列。
 @param[in] mask_begin 開始文字の集合。マスクしない場合は NULL。
 @param[in] mask_end 開始文字に対応する順に並べた終了文字。開始文字以上の個数が必要。
 @param[in] skip 読み飛ばす文字。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 strings* result = libis_strings_split_mask(str, mask_begin, mask_end, skip);
 @endcode
 @see libis_char_new(), libis_str_create_mask(), libis_strings_new(), libis_strings_item_set(), libis_char_del()
 @endif
 */
strings* libis_strings_split_mask(char *str, char *mask_begin, char *mask_end, char *skip)
{
  int i,len,n,flag;
  char *s,*t,*m=NULL;
  strings *list;
  // copy
  s=libis_char_new(str,skip);
  if(!s || strlen(s)>INT_MAX){ free(s); LIBIS_FAIL(); }
  len=(int)strlen(s);
  m=libis_str_create_mask(s,mask_begin,mask_end);
  // count tokens
  n=0; flag=0;
  for(i=0; i<len; i++){
    if(m[i]=='(' || m[i]==')'){ s[i]='\0'; flag=0; }
    else{ if(flag==0){ flag=1; n++; } }
  }
  // allocate list
  list=libis_strings_new(n);
  // copy strings
  t=s;
  for(i=0; i<list->n; i++){
    while((*t)=='\0') t++;
    libis_strings_item_set(list,i,t,skip);
    while((*t)!='\0') t++;
  }
  // free
  s=libis_char_del(s);
  m=libis_char_del(m);
  // done
  return list;
}

///////////////////////////////////

/**
 @if en
 @brief Separate numeric fields, preserving signs in scientific notation.
 @param[in] s Input s.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings* result = libis_strings_split_number(s);
 @endcode
 @see libis_char_clone(), libis_char_match_any(), libis_strings_resize(), libis_strings_item_set()
 @else
 @brief 指数部の符号を保ち、区切られた数値を別々の要素に分割。
 @param[in] s 入力 s。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings* result = libis_strings_split_number(s);
 @endcode
 @see libis_char_clone(), libis_char_match_any(), libis_strings_resize(), libis_strings_item_set()
 @endif
 */
strings* libis_strings_split_number(char *s)
{
  if(!s || strlen(s)>=INT_MAX) LIBIS_FAIL();
  int n=(int)strlen(s), mode=0, start=-1, count=0;
  char *copy=libis_char_clone(s);
  strings *list=libis_strings_new(0);
  for(int i=0;i<=n;i++){
    /* Continue the current token, including the sign of an exponent. */
         if(mode==0 && libis_char_match_any(s[i],STR_SIGN,  NULL)){ mode=1; }
    else if(mode==0 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==0 && libis_char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==1 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==1 && libis_char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==2 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==2 && libis_char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    else if(mode==2 && libis_char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==3 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=4; }
    else if(mode==3 && libis_char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==4 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=4; }
    else if(mode==4 && libis_char_match_any(s[i],STR_EXP,   NULL)){ mode=5; }
    else if(mode==5 && libis_char_match_any(s[i],STR_SIGN,  NULL)){ mode=6; }
    else if(mode==5 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else if(mode==6 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else if(mode==7 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=7; }
    else                                                    { mode=0; }
    if(!mode && start>=0){
      char saved=copy[i];
      copy[i]=0;
      if(count==list->n) libis_strings_resize(list,count>INT_MAX/2 ? n : (count ? 2*count : 1));
      libis_strings_item_set(list,count++,copy+start,NULL);
      copy[i]=saved;
      start=-1;
    }
    if(mode==0 && libis_char_match_any(s[i],STR_SIGN,  NULL)){ mode=1; }
    else if(mode==0 && libis_char_match_any(s[i],STR_DIGITS,NULL)){ mode=2; }
    else if(mode==0 && libis_char_match_any(s[i],STR_POINT, NULL)){ mode=3; }
    if(mode && start<0) start=i;
  }
  libis_char_del(copy);
  libis_strings_resize(list,count);
  return list;
}

///////////////////////////////////


/**
 @if en
 @brief Compare two string lists.
 @param[in] f Input f.
 @param[in] g Input g.
 @return Negative, zero or positive in lexicographic order. A proper prefix sorts first.
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 int result = libis_strings_cmp(f, g);
 @endcode
 @see libis_char_cmp()
 @else
 @brief 二つの文字列リストを比較。
 @param[in] f 入力 f。
 @param[in] g 入力 g。
 @return 辞書順に比較して負、0、正を返す。先頭部分が一致すれば短いリストが先。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 int result = libis_strings_cmp(f, g);
 @endcode
 @see libis_char_cmp()
 @endif
 */
int libis_strings_cmp(strings *f, strings *g)
{
  int i,value;
  for(i=0; i<MIN2(f->n,g->n); i++){
    value=libis_char_cmp(f->str[i],g->str[i]);
    if(value){ return value; }
  }
  if     (f->n < g->n){ return -1; }
  else if(f->n > g->n){ return +1; }
  else                { return  0; }
}

///////////////////////////////////

/**
 @if en
 @brief Return four slots in order: first real and imaginary parts, then second real and imaginary parts. Missing endpoints leave NULL slots.
 @param[in] str NUL-terminated text.
 @return Owned result if non-NULL. Release with libis_strings_del().
 @details Use valid inputs and distinct writable storage. No floating-point rounding.
 @code{.c}
 strings * result = libis_strings_split_complex_interval_parts(str);
 @endcode
 @see libis_strings_new(), libis_strings_split(), libis_strings_size(), libis_strings_at(), libis_strings_item_set()
 @else
 @brief 第 1 端点の実部・虚部、第 2 端点の実部・虚部の順に 4 要素を返す。省略された端点の要素は NULL。
 @param[in] str NUL 終端文字列。
 @return 非 NULL の結果は libis_strings_del() で解放する。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。
 @code{.c}
 strings * result = libis_strings_split_complex_interval_parts(str);
 @endcode
 @see libis_strings_new(), libis_strings_split(), libis_strings_size(), libis_strings_at(), libis_strings_item_set()
 @endif
 */
strings *libis_strings_split_complex_interval_parts(char *str)
{
  int i;
  strings *a=NULL,*b=NULL,*c=NULL;
  c=libis_strings_new(4);
  a=libis_strings_split(str,", ",NULL,NULL,"()[] \n\t");
  if(libis_strings_size(a)>=1 && libis_strings_at(a,0)!=NULL){
    if(strlen(libis_strings_at(a,0))==1 && libis_str_has_any_char(libis_strings_at(a,0),"iIjJ")){ libis_strings_item_set(a,0,"1i","()[] \n\t"); }
    b=libis_strings_split_number(libis_strings_at(a,0));
    if(libis_strings_size(b)>=1 && libis_strings_at(b,0)!=NULL){ libis_strings_item_set(c,0,libis_strings_at(b,0),"()[] \n\t"); }
    if(libis_strings_size(b)>=2 && libis_strings_at(b,1)!=NULL){ libis_strings_item_set(c,1,libis_strings_at(b,1),"()[] \n\t"); }
    b=libis_strings_del(b);
    if(libis_str_has_any_char(libis_strings_at(a,0),"iIjJ") && libis_strings_at(c,0)!=NULL && libis_strings_at(c,1)==NULL){
      libis_strings_item_set(c,1,libis_strings_at(c,0),"()[] \n\t");
      libis_strings_item_del(c,0);
    }    
  }
  if(libis_strings_size(a)>=2 && libis_strings_at(a,1)!=NULL){
    if(strlen(libis_strings_at(a,1))==1 && libis_str_has_any_char(libis_strings_at(a,1),"iIjJ")){ libis_strings_item_set(a,1,"1i","()[] \n\t"); }
    b=libis_strings_split_number(libis_strings_at(a,1));
    if(libis_strings_size(b)>=1 && libis_strings_at(b,0)!=NULL){ libis_strings_item_set(c,2,libis_strings_at(b,0),"()[] \n\t"); }
    if(libis_strings_size(b)>=2 && libis_strings_at(b,1)!=NULL){ libis_strings_item_set(c,3,libis_strings_at(b,1),"()[] \n\t"); }
    b=libis_strings_del(b);
    if(libis_str_has_any_char(libis_strings_at(a,1),"iIjJ") && libis_strings_at(c,2)!=NULL && libis_strings_at(c,3)==NULL){
      libis_strings_item_set(c,3,libis_strings_at(c,2),"()[] \n\t");
      libis_strings_item_del(c,2);
    }    
  }
  for(i=0; i<4; i++){
    if(libis_strings_at(c,i)!=NULL && STR_EQ(libis_strings_at(c,i),"+")){ libis_strings_item_set(c,i,"1","()[] \n\t"); }
    if(libis_strings_at(c,i)!=NULL && STR_EQ(libis_strings_at(c,i),"-")){ libis_strings_item_set(c,i,"-1","()[] \n\t"); }
  }
  if(libis_strings_at(c,0)!=NULL && libis_strings_at(c,1)==NULL){ libis_strings_item_set(c,1,"0","()[] \n\t"); }
  if(libis_strings_at(c,2)!=NULL && libis_strings_at(c,3)==NULL){ libis_strings_item_set(c,3,"0","()[] \n\t"); }
  if(libis_strings_at(c,0)==NULL && libis_strings_at(c,1)!=NULL){ libis_strings_item_set(c,0,"0","()[] \n\t"); }
  if(libis_strings_at(c,2)==NULL && libis_strings_at(c,3)!=NULL){ libis_strings_item_set(c,2,"0","()[] \n\t"); }
  a=libis_strings_del(a);
  return c;
}


//EOF
