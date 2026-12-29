/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F) func_retain(F)


/////////////////////////////////////////////

static char *format_script(const char *fmt,va_list args)
{
  va_list copy;
  va_copy(copy,args);
  int n=vsnprintf(NULL,0,fmt,copy);
  va_end(copy);
  if(n<0) return NULL;
  char *s=malloc((size_t)n+1);
  if(s && vsnprintf(s,(size_t)n+1,fmt,args)!=n){ free(s); return NULL; }
  return s;
}

/**
 @if en
 @brief Parse a formatted expression.
 @param[in] fmt Format string.
 @param[in] ... Values matching fmt.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t *result = func_scriptf("%s", "1");
 @endcode
 @see func_script()
 @else
 @brief 書式付きの数式を解析。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt に対応する値。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t *result = func_scriptf("%s", "1");
 @endcode
 @see func_script()
 @endif
 */
func_t *func_scriptf(char* fmt, ...)
{
  func_t *f=NULL;
  char *str=NULL;
  va_list argp;
  va_start(argp,fmt);
  str=format_script(fmt,argp);
  va_end(argp);
  if(!str) LIBIS_FAIL();
  f=func_script(str);
  free(str);
  return f;
}

/**
 @if en
 @brief Parse and echo a formatted expression.
 @param[in] fmt Format string.
 @param[in] ... Values matching fmt.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t *result = func_scriptf_echo("%s", "1");
 @endcode
 @see func_script()
 @else
 @brief 書式付きの数式を解析して表示。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt に対応する値。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t *result = func_scriptf_echo("%s", "1");
 @endcode
 @see func_script()
 @endif
 */
func_t *func_scriptf_echo(char* fmt, ...)
{
  func_t *f=NULL;
  char *str=NULL;
  va_list argp;
  va_start(argp,fmt);
  str=format_script(fmt,argp);
  va_end(argp);
  if(!str) LIBIS_FAIL();
  printf("%s",str);
  f=func_script(str);
  free(str);
  return f;
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Parse an expression.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Numeric steps use the underlying scalar precision and rounding. Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t * result = func_script(str);
 @endcode
 @see func_init(), func_strings_char(), func_null_script(), func_nan_script(), func_inf_script()
 @else
 @brief 数式を解析。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_script(str);
 @endcode
 @see func_init(), func_strings_char(), func_null_script(), func_nan_script(), func_inf_script()
 @endif
 */
func_t *func_script(char *str)
{
  func_t *f=NULL;
  func_init();
  f=func_strings_char(str);
  f=func_null_script(f);    // NULL
  f=func_nan_script(f);     // nan
  f=func_inf_script(f);     // inf
  f=func_zero_script(f);    // 0
  f=func_one_script(f);     // 1
  f=func_bigint_script(f);  // Z, Q
  f=func_real_script(f);    // R
  f=func_var_script(f);     // var: #0, #1, #2, ...
  f=func_set_script(f);     // =, def
  f=func_add_script(f);     // +
  f=func_sub_script(f);     // -
  f=func_mul_script(f);     // *
  f=func_div_script(f);     // /
  f=func_pow_script(f);     // ^
  f=func_bracket_script(f); // (......)
  f=func_list_script(f);    // list: {......}, [......]
  f=func_builtin_script(f); // built-in: f, f(...)
  f=func_def_script(f);     // def: f, f(...)
  if(func_is_strings(f)){
    printf("Error in func_script(char *str)\n");
    printf("str='%s'\n",str);
    printf("f="); func_print(f); printf("\n");
    LIBIS_FAIL();
  }
  return f;
}

//////////////////////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse bracket syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_bracket_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split_mask()
 @else
 @brief 括弧の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_bracket_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), strings_split_mask()
 @endif
 */
func_t *func_bracket_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^(%m+)$",BLK0,BLK1)){
      a=strings_split_mask(func_strings_at(f,0),BLK0,BLK1,SPC);
      if(strings_size(a)==1){	
	g=func_script(strings_at(a,0));
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}

/**
 @if en
 @brief Parse null syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_null_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_del()
 @else
 @brief 空値の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_null_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_del()
 @endif
 */
func_t *func_null_script(func_t *f)
{
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1 && str_match(func_strings_at(f,0),"^NULL$",BLK0,BLK1)){
    g=NULL;
    f=func_del(f);
  }else{ g=f; }
  return g;
}




//EOF
