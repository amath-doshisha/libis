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
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_STRINGS`, `ptype = FUNC_P_STRINGS`, `print = libis_func_strings_print`.
 @code{.c}
 func_t * result = libis_func_op_strings_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief strings の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_STRINGS`, `ptype = FUNC_P_STRINGS`, `print = libis_func_strings_print`。
 @code{.c}
 func_t * result = libis_func_op_strings_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_strings_new(void)
{
  func_t *f=libis_func_builtin_new(__func_strings);
  libis_func_builtin_p(f)->order=FUNC_ORDER_STRINGS;
  libis_func_builtin_p(f)->ptype=FUNC_P_STRINGS;
  libis_func_builtin_p(f)->p_new=libis_func_strings_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_strings_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_strings_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_strings_p_cmp;
  libis_func_builtin_p(f)->print=libis_func_strings_print;
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Initialize the string list payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_strings_p_new(f);
 @endcode
 @see libis_func_strings_p_del(), libis_strings_new()
 @else
 @brief f の文字列リストデータを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_strings_p_new(f);
 @endcode
 @see libis_func_strings_p_del(), libis_strings_new()
 @endif
 */
void libis_func_strings_p_new(func_t *f)
{
  if(f->p.s!=NULL){ libis_func_strings_p_del(f); }
  f->ptype=FUNC_P_STRINGS;
  f->p.s=libis_strings_new(0);
}

/**
 @if en
 @brief Release the string list payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_strings_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_strings_del()
 @else
 @brief f の文字列リストデータを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_strings_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_strings_del()
 @endif
 */
void libis_func_strings_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("libis_func_strings_p_del",f); }
  if(f->p.s!=NULL){
    f->ptype=FUNC_P_NULL;
    f->p.s=libis_strings_del(f->p.s);
  }
}

/**
 @if en
 @brief Copy the string list payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Source string-list node distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_strings_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_strings_p_del(), libis_strings_new_clone()
 @else
 @brief g の文字列リストデータを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f と異なる複製元の文字列リストノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_strings_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_strings_p_del(), libis_strings_new_clone()
 @endif
 */
void libis_func_strings_p_clone(func_t *f, func_t *g)
{
  if(libis_func_ptype(g)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG2("libis_func_strings_p_clone",f,g); }
  if(f->p.s!=NULL){ libis_func_strings_p_del(f); }
  f->ptype=FUNC_P_STRINGS;
  f->p.s=libis_strings_new_clone(g->p.s);
}

/**
 @if en
 @brief Compare two string lists in index order.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return First nonzero string comparison. If the common prefix matches, compare lengths, returning zero for equal lengths.
 @code{.c}
 int result = libis_func_strings_p_cmp(f, g);
 @endcode
 @see func_strings.c
 @else
 @brief 二つの文字列リストを添字順に比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 最初の非零の文字列比較結果。共通部分が一致したら長さを比較し、長さも同じなら 0。
 @code{.c}
 int result = libis_func_strings_p_cmp(f, g);
 @endcode
 @see func_strings.c
 @endif
 */
int libis_func_strings_p_cmp(func_t *f, func_t *g)
{
  return libis_strings_cmp(f->p.s,g->p.s);
}

/////////////////////////////////////

/**
 @if en
 @brief Release the old storage and transfer ownership of s to f.
 @param[in,out] f Expression to update.
 @param[in] s Transfer a separately allocated string list to f.
 @details No return value. Do not free s after transfer.
 @code{.c}
 libis_func_strings_p_replace(f, s);
 @endcode
 @see libis_func_ptype(), libis_func_strings_p_del()
 @else
 @brief 旧ストレージを解放して s の所有権を f に移す。
 @param[in,out] f 更新対象の式。
 @param[in] s 元のリストとは別に確保した文字列リストの所有権を f に渡す。
 @details 戻り値なし。移譲後に s を単独で解放しない。
 @code{.c}
 libis_func_strings_p_replace(f, s);
 @endcode
 @see libis_func_ptype(), libis_func_strings_p_del()
 @endif
 */
void libis_func_strings_p_replace(func_t *f, strings *s)
{
  if(libis_func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("libis_func_strings_p_replace",f); }
  libis_func_strings_p_del(f);
  f->ptype=FUNC_P_STRINGS;
  f->p.s=s;
}

/////////////////////////////////////

/**
 @if en
 @brief Access the strings payload.
 @param[in] f Expression node f.
 @return Borrowed strings *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 strings * result = libis_func_strings_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 文字列リストの付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する strings *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 strings * result = libis_func_strings_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
strings *libis_func_strings_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_STRINGS){ FUNC_ERROR_ARG1("libis_func_strings_p",f); }
  return f->p.s;
}

/**
 @if en
 @brief Return the length of the string list.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_strings_size(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 文字列リストの要素数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_strings_size(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_strings_size(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL){ FUNC_ERROR_ARG1("libis_func_strings_size",f); }
  return f->p.s->n;
}

/**
 @if en
 @brief Borrow the string at index i.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed string or NULL for an unset slot. Do not free it.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 char * result = libis_func_strings_at(f, i);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 添字 i の文字列を借用する。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用した文字列。未設定なら NULL。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 char * result = libis_func_strings_at(f, i);
 @endcode
 @see libis_func_ptype()
 @endif
 */
char *libis_func_strings_at(func_t *f, int i)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL || f->p.s->str==NULL || i<0 || i>=f->p.s->n){ FUNC_ERROR_ARG1("libis_func_strings_at",f); }
  return f->p.s->str[i];
}


/**
 @if en
 @brief Trim spaces, tabs and newlines at both ends, then copy to slot i, extending the list as needed.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] str NUL-terminated text.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_strings_set(f, i, str);
 @endcode
 @see libis_func_ptype(), libis_strings_item_set()
 @else
 @brief 両端の空白、タブ、改行を除いて添字 i に複製する。必要ならリストを拡張する。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] str NUL 終端文字列。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_strings_set(f, i, str);
 @endcode
 @see libis_func_ptype(), libis_strings_item_set()
 @endif
 */
void libis_func_strings_set(func_t *f, int i, char *str)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_STRINGS || f->p.s==NULL){ FUNC_ERROR_ARG1("libis_func_strings_set",f); }
  libis_strings_item_set(f->p.s,i,str,SKIP_SPC);
  return;
}

/////////////////////////////////////

/**
 @if en
 @brief Split str at separators outside masked regions.
 @param[in] str NUL-terminated text.
 @param[in] sep Set of separator characters.
 @param[in] mask_begin Opening delimiters for protected regions.
 @param[in] mask_end Matching closing delimiters in the same order.
 @param[in] skip Characters to skip.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see libis_strings_split(), libis_func_strings(), libis_func_strings_p_replace()
 @else
 @brief 保護された範囲の外にある区切りで str を分割する。
 @param[in] str NUL 終端文字列。
 @param[in] sep 区切り文字の集合。
 @param[in] mask_begin 保護区間の開始文字を並べた文字列。
 @param[in] mask_end 開始文字と同じ順に対応する終了文字を並べた文字列。
 @param[in] skip 読み飛ばす文字。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_strings_split(str, sep, mask_begin, mask_end, skip);
 @endcode
 @see libis_strings_split(), libis_func_strings(), libis_func_strings_p_replace()
 @endif
 */
func_t *libis_func_strings_split(char *str, char *sep, char *mask_begin, char *mask_end, char *skip)
{
  func_t *f=NULL;
  strings *a=NULL;
  a=libis_strings_split(str,sep,mask_begin,mask_end,skip);
  f=libis_func_strings(0);
  libis_func_strings_p_replace(f,a);
  return f;
}

/////////////////////////////////////

/**
 @if en
 @brief Print quoted strings and show unset slots as unquoted NULL.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_strings_print(f);
 @endcode
 @see libis_func_strings_size(), libis_func_strings_at()
 @else
 @brief 文字列を引用符で囲んで表示し、未設定の位置には引用符なしで NULL と表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_strings_print(f);
 @endcode
 @see libis_func_strings_size(), libis_func_strings_at()
 @endif
 */
void libis_func_strings_print(func_t *f)
{
  int i;
  printf("[");
  for(i=0; i<libis_func_strings_size(f); i++){
    const char *entry=libis_func_strings_at(f,i);
    if(entry) printf("'%s'",entry);
    else printf("NULL");
    if(i<libis_func_strings_size(f)-1) printf(" ");
  }
  printf("]");
}

/////////////////////////////////////

/**
 @if en
 @brief Test for strings.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_strings(f);
 @endcode
 @see func_strings.c
 @else
 @brief 文字列リストかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_strings(f);
 @endcode
 @see func_strings.c
 @endif
 */
int libis_func_is_strings(func_t *f)
{
  return libis_func_is(f,__func_strings);
}

/**
 @if en
 @brief Create an expression holding a string list.
 @param[in] n Initial number of unset slots. Nonpositive values give an empty list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_strings(n);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new()
 @else
 @brief 文字列リストを格納する式を作る。
 @param[in] n 未設定の格納位置の初期個数。0 以下なら空のリスト。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_strings(n);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new()
 @endif
 */
func_t *libis_func_strings(int n)
{
  func_t *f=NULL;
  f=libis_func_new(__func_strings);
  libis_func_strings_p_replace(f,libis_strings_new(n));
  return f;
}

/**
 @if en
 @brief Construct a string list from a string array.
 @param[in] str Array of NUL-terminated strings with a final NULL pointer.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_strings_str(str);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new_str()
 @else
 @brief 文字列配列から文字列リストを作る。
 @param[in] str NUL 終端文字列のポインタを並べ、末尾に NULL ポインタを置いた配列。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_strings_str(str);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new_str()
 @endif
 */
func_t *libis_func_strings_str(char *str[])
{
  func_t *f=NULL;
  f=libis_func_new(__func_strings);
  libis_func_strings_p_replace(f,libis_strings_new_str(str,NULL));
  return f;
}

/**
 @if en
 @brief Copy the supplied string list into an expression.
 @param[in] str String list to copy. The caller retains ownership.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_strings_strings(str);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new_clone()
 @else
 @brief 指定された文字列リストを式に複製する。
 @param[in] str 複製する文字列リスト。所有権は呼出側に残る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_strings_strings(str);
 @endcode
 @see libis_func_new(), libis_func_strings_p_replace(), libis_strings_new_clone()
 @endif
 */
func_t *libis_func_strings_strings(strings *str)
{
  func_t *f=NULL;
  f=libis_func_new(__func_strings);
  libis_func_strings_p_replace(f,libis_strings_new_clone(str));
  return f;
}

/**
 @if en
 @brief Construct a single-entry string list.
 @param[in] str NUL-terminated text.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_strings_char(str);
 @endcode
 @see libis_func_new(), libis_func_strings_set()
 @else
 @brief 文字列を一つ含むリストを作る。
 @param[in] str NUL 終端文字列。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_strings_char(str);
 @endcode
 @see libis_func_new(), libis_func_strings_set()
 @endif
 */
func_t *libis_func_strings_char(char *str)
{
  func_t *f=NULL;
  f=libis_func_new(__func_strings);
  libis_func_strings_set(f,0,str);
  return f;
}

////////////////////////////////

//EOF
