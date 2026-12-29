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

#define FR(F) libis_func_retain(F)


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
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t *result = libis_func_scriptf("%s", "1");
 @endcode
 @see libis_func_script()
 @else
 @brief 書式付きの数式を解析。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt に対応する値。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t *result = libis_func_scriptf("%s", "1");
 @endcode
 @see libis_func_script()
 @endif
 */
func_t *libis_func_scriptf(char* fmt, ...)
{
  func_t *f=NULL;
  char *str=NULL;
  va_list argp;
  va_start(argp,fmt);
  str=format_script(fmt,argp);
  va_end(argp);
  if(!str) LIBIS_FAIL();
  f=libis_func_script(str);
  free(str);
  return f;
}

/**
 @if en
 @brief Print the formatted text without a trailing newline before parsing it.
 @param[in] fmt Format string.
 @param[in] ... Values matching fmt.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t *result = libis_func_scriptf_echo("%s", "1");
 @endcode
 @see libis_func_script()
 @else
 @brief 書式に従って生成した文字列を改行を付けずに表示してから解析する。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt に対応する値。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t *result = libis_func_scriptf_echo("%s", "1");
 @endcode
 @see libis_func_script()
 @endif
 */
func_t *libis_func_scriptf_echo(char* fmt, ...)
{
  func_t *f=NULL;
  char *str=NULL;
  va_list argp;
  va_start(argp,fmt);
  str=format_script(fmt,argp);
  va_end(argp);
  if(!str) LIBIS_FAIL();
  printf("%s",str);
  f=libis_func_script(str);
  free(str);
  return f;
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Parse an expression.
 @param[in] str NUL-terminated text.
 @return Parsed expression to release with libis_func_del(), or NULL for the null literal.
 @details Numeric steps use the underlying scalar precision and rounding. Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_script(str);
 @endcode
 @see libis_func_init(), libis_func_strings_char(), libis_func_null_script(), libis_func_nan_script(), libis_func_inf_script()
 @else
 @brief 数式を解析。
 @param[in] str NUL 終端文字列。
 @return 解析した式は libis_func_del() で解放する。空値を表すリテラルには NULL を返す。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_script(str);
 @endcode
 @see libis_func_init(), libis_func_strings_char(), libis_func_null_script(), libis_func_nan_script(), libis_func_inf_script()
 @endif
 */
func_t *libis_func_script(char *str)
{
  func_t *f=NULL;
  libis_func_init();
  f=libis_func_strings_char(str);
  f=libis_func_null_script(f);    // NULL
  f=libis_func_nan_script(f);     // nan
  f=libis_func_inf_script(f);     // inf
  f=libis_func_zero_script(f);    // 0
  f=libis_func_one_script(f);     // 1
  f=libis_func_bigint_script(f);  // Z, Q
  f=libis_func_real_script(f);    // R
  f=libis_func_var_script(f);     // var: #0, #1, #2, ...
  f=libis_func_set_script(f);     // =, def
  f=libis_func_add_script(f);     // +
  f=libis_func_sub_script(f);     // -
  f=libis_func_mul_script(f);     // *
  f=libis_func_div_script(f);     // /
  f=libis_func_pow_script(f);     // ^
  f=libis_func_bracket_script(f); // (......)
  f=libis_func_list_script(f);    // list: {......}, [......]
  f=libis_func_builtin_script(f); // built-in: f, f(...)
  f=libis_func_def_script(f);     // def: f, f(...)
  if(libis_func_is_strings(f)){
    printf("Error in libis_func_script(char *str)\n");
    printf("str='%s'\n",str);
    printf("f="); libis_func_print(f); printf("\n");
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
 @return Parsed contents, including NULL, or f unchanged if the text is not parenthesized. Release the result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_bracket_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split_mask()
 @else
 @brief 括弧の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 丸括弧内の解析結果（NULL を含む）。該当しない場合は f をそのまま返す。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_bracket_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_strings_split_mask()
 @endif
 */
func_t *libis_func_bracket_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^(%m+)$",BLK0,BLK1)){
      a=libis_strings_split_mask(libis_func_strings_at(f,0),BLK0,BLK1,SPC);
      if(libis_strings_size(a)==1){
	g=libis_func_script(libis_strings_at(a,0));
        libis_func_del(f);
        libis_strings_del(a);
        return g;
      }
    }
  }
  libis_strings_del(a);
  return f;
}

/**
 @if en
 @brief Parse null syntax.
 @param[in] f Transfer one owned reference.
 @return NULL for a single string matching "NULL", otherwise f unchanged. Release the result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_null_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_del()
 @else
 @brief 空値の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 文字列が一つだけで "NULL" に一致する場合は NULL、それ以外は f をそのまま返す。結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_null_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_del()
 @endif
 */
func_t *libis_func_null_script(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1 && libis_str_match(libis_func_strings_at(f,0),"^NULL$",BLK0,BLK1)){
    g=NULL;
    f=libis_func_del(f);
  }else{ g=f; }
  return g;
}




//EOF
