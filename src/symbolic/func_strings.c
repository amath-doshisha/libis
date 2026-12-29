/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_func.h"

#define SKIP_SPC " \t\n"

////////////////////////////////

static char *__func_strings="@S";

////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for strings.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_STRINGS`, `ptype = FUNC_P_STRINGS`, `print = func_strings_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_strings_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief strings の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_STRINGS`, `ptype = FUNC_P_STRINGS`, `print = func_strings_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_strings_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_strings_new(void)
{
  func_t *f=func_builtin_new(__func_strings);
  func_builtin_p(f)->order=FUNC_ORDER_STRINGS;
  func_builtin_p(f)->ptype=FUNC_P_STRINGS;
  func_builtin_p(f)->p_new=func_strings_p_new;
  func_builtin_p(f)->p_del=func_strings_p_del;
  func_builtin_p(f)->p_clone=func_strings_p_clone;
  func_builtin_p(f)->p_cmp=func_strings_p_cmp;
  func_builtin_p(f)->print=func_strings_print;
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Construct strings p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_strings_p_new(f);
 @endcode
 @see func_strings_p_del(), strings_new()
 @else
 @brief 文字列リスト・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_strings_p_new(f);
 @endcode
 @see func_strings_p_del(), strings_new()
 @endif
 */
void func_strings_p_new(func_t *f)
{
  if(f->p.s!=NULL){ func_strings_p_del(f); }
  f->ptype=FUNC_P_STRINGS;
  f->p.s=strings_new(0);
}

/**
 @if en
 @brief Symbolic expressions: strings p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_strings_p_del(f);
 @endcode
 @see func_ptype(), strings_del()
 @else
 @brief 数式処理の文字列リスト・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_strings_p_del(f);
 @endcode
 @see func_ptype(), strings_del()
 @endif
 */
void func_strings_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("func_strings_p_del",f); }
  if(f->p.s!=NULL){
    f->ptype=FUNC_P_NULL;
    f->p.s=strings_del(f->p.s);
  }
}

/**
 @if en
 @brief Symbolic expressions: strings p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_strings_p_clone(f, g);
 @endcode
 @see func_ptype(), func_strings_p_del(), strings_new_clone()
 @else
 @brief 数式処理の文字列リスト・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_strings_p_clone(f, g);
 @endcode
 @see func_ptype(), func_strings_p_del(), strings_new_clone()
 @endif
 */
void func_strings_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG2("func_strings_p_clone",f,g); }
  if(f->p.s!=NULL){ func_strings_p_del(f); }
  f->ptype=FUNC_P_STRINGS;
  f->p.s=strings_new_clone(g->p.s);
}

/**
 @if en
 @brief Compare strings p operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Return expressions include `strings_cmp(f->p.s,g->p.s)`.
 @code{.c}
 int result = func_strings_p_cmp(f, g);
 @endcode
 @see func_strings.c
 @else
 @brief 文字列リスト付加データを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 戻り式の例は `strings_cmp(f->p.s,g->p.s)`。
 @code{.c}
 int result = func_strings_p_cmp(f, g);
 @endcode
 @see func_strings.c
 @endif
 */
int func_strings_p_cmp(func_t *f, func_t *g)
{
  return strings_cmp(f->p.s,g->p.s);
}

/////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: strings p replace.
 @param[in,out] f Expression to update.
 @param[in] s Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_strings_p_replace(f, s);
 @endcode
 @see func_ptype(), func_strings_p_del()
 @else
 @brief 数式処理の文字列リスト・付加データ・置換。
 @param[in,out] f 更新対象の式。
 @param[in] s 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_strings_p_replace(f, s);
 @endcode
 @see func_ptype(), func_strings_p_del()
 @endif
 */
void func_strings_p_replace(func_t *f, strings *s)
{
  if(func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("func_strings_p_replace",f); }
  func_strings_p_del(f);
  f->ptype=FUNC_P_STRINGS;
  f->p.s=s;
}

/////////////////////////////////////

/**
 @if en
 @brief Access the strings payload.
 @param[in] f Expression node f.
 @return Borrowed strings *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.s`.
 @code{.c}
 strings * result = func_strings_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 文字列リストの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する strings *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.s`。
 @code{.c}
 strings * result = func_strings_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
strings *func_strings_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("func_strings_p",f); }
  return f->p.s;
}

/**
 @if en
 @brief Symbolic expressions: strings size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.s->n`.
 @code{.c}
 int result = func_strings_size(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の文字列リスト・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.s->n`。
 @code{.c}
 int result = func_strings_size(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_strings_size(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL){ FUNC_ERROR_ARG1("func_strings_size",f); }
  return f->p.s->n;
}

/**
 @if en
 @brief Symbolic expressions: strings at.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed char *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.s->str[i]`.
 @code{.c}
 char * result = func_strings_at(f, i);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の文字列リスト・要素参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用する char *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.s->str[i]`。
 @code{.c}
 char * result = func_strings_at(f, i);
 @endcode
 @see func_ptype()
 @endif
 */
char *func_strings_at(func_t *f, int i)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL || f->p.s->str==NULL){ FUNC_ERROR_ARG1("func_strings_at",f); }
  return f->p.s->str[i];
}


/**
 @if en
 @brief Symbolic expressions: strings set.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] str NUL-terminated text.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_strings_set(f, i, str);
 @endcode
 @see func_ptype(), strings_item_set()
 @else
 @brief 数式処理の文字列リスト・設定。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] str NUL 終端文字列。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_strings_set(f, i, str);
 @endcode
 @see func_ptype(), strings_item_set()
 @endif
 */
void func_strings_set(func_t *f, int i, char *str)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL){ FUNC_ERROR_ARG1("func_strings_set",f); }
  strings_item_set(f->p.s,i,str,SKIP_SPC);
  return;
}

/////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: strings split.
 @param[in] str NUL-terminated text.
 @param[in] sep Separator.
 @param[in] mask_begin Argument `char *mask_begin`.
 @param[in] mask_end Argument `char *mask_end`.
 @param[in] skip Characters to skip.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see strings_split(), func_strings(), func_strings_p_replace()
 @else
 @brief 数式処理の文字列リスト・分割。
 @param[in] str NUL 終端文字列。
 @param[in] sep 区切り文字。
 @param[in] mask_begin 引数 mask_begin（宣言の型を使用）。
 @param[in] mask_end 引数 mask_end（宣言の型を使用）。
 @param[in] skip 読み飛ばす文字。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see strings_split(), func_strings(), func_strings_p_replace()
 @endif
 */
func_t *func_strings_split(char *str, char *sep, char *mask_begin, char *mask_end, char *skip)
{
  func_t *f=NULL;
  strings *a=NULL;
  a=strings_split(str,sep,mask_begin,mask_end,skip);
  f=func_strings(0);
  func_strings_p_replace(f,a);
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Print the strings representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_strings_print(f);
 @endcode
 @see func_strings_size(), func_strings_at()
 @else
 @brief 文字列リストを表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_strings_print(f);
 @endcode
 @see func_strings_size(), func_strings_at()
 @endif
 */
void func_strings_print(func_t *f)
{
  int i;
  printf("[");
  for(i=0; i<func_strings_size(f); i++){
    printf("'%s'",func_strings_at(f,i));
    if(i<func_strings_size(f)-1) printf(" ");
  }
  printf("]");
}

/////////////////////////////////////

/**
 @if en
 @brief Test for strings.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_strings)`.
 @code{.c}
 int result = func_is_strings(f);
 @endcode
 @see func_strings.c
 @else
 @brief 文字列リストかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_strings)`。
 @code{.c}
 int result = func_is_strings(f);
 @endcode
 @see func_strings.c
 @endif
 */
int func_is_strings(func_t *f)
{
  return func_is(f,__func_strings);
}

/**
 @if en
 @brief Symbolic expressions: strings.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_strings(n);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new()
 @else
 @brief 数式処理の文字列リスト。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_strings(n);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new()
 @endif
 */
func_t *func_strings(int n)
{
  func_t *f=NULL;
  f=func_new(__func_strings);
  func_strings_p_replace(f,strings_new(n));
  return f;
}

/**
 @if en
 @brief Symbolic expressions: strings str.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_strings_str(str);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new_str()
 @else
 @brief 数式処理の文字列リスト・文字列。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_strings_str(str);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new_str()
 @endif
 */
func_t *func_strings_str(char *str[])
{
  func_t *f=NULL;
  f=func_new(__func_strings);
  func_strings_p_replace(f,strings_new_str(str,NULL));
  return f;
}

/**
 @if en
 @brief Symbolic expressions: strings strings.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_strings_strings(str);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new_clone()
 @else
 @brief 数式処理の文字列リスト・文字列リスト。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_strings_strings(str);
 @endcode
 @see func_new(), func_strings_p_replace(), strings_new_clone()
 @endif
 */
func_t *func_strings_strings(strings *str)
{
  func_t *f=NULL;
  f=func_new(__func_strings);
  func_strings_p_replace(f,strings_new_clone(str));
  return f;
}

/**
 @if en
 @brief Symbolic expressions: strings char.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_strings_char(str);
 @endcode
 @see func_new(), func_strings_set()
 @else
 @brief 数式処理の文字列リスト・文字列。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_strings_char(str);
 @endcode
 @see func_new(), func_strings_set()
 @endif
 */
func_t *func_strings_char(char *str)
{
  func_t *f=NULL;
  f=func_new(__func_strings);
  func_strings_set(f,0,str);
  return f;
}

////////////////////////////////

//EOF
