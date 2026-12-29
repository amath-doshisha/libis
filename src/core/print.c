/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_print.h"
#include"is_macros.h"

/**
 @if en
 @brief Emit the ANSI reset sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_reset();
 @endcode
 @see fprint_reset()
 @else
 @brief 標準出力 に ANSI 制御列（reset）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_reset();
 @endcode
 @see fprint_reset()
 @endif
 */
void print_reset()        { fprint_reset(stdout); }
/**
 @if en
 @brief Emit the ANSI black sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_black();
 @endcode
 @see fprint_black()
 @else
 @brief 標準出力 に ANSI 制御列（black）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_black();
 @endcode
 @see fprint_black()
 @endif
 */
void print_black()        { fprint_black(stdout); }
/**
 @if en
 @brief Emit the ANSI red sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_red();
 @endcode
 @see fprint_red()
 @else
 @brief 標準出力 に ANSI 制御列（red）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_red();
 @endcode
 @see fprint_red()
 @endif
 */
void print_red()          { fprint_red(stdout); }
/**
 @if en
 @brief Emit the ANSI green sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_green();
 @endcode
 @see fprint_green()
 @else
 @brief 標準出力 に ANSI 制御列（green）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_green();
 @endcode
 @see fprint_green()
 @endif
 */
void print_green()        { fprint_green(stdout); }
/**
 @if en
 @brief Emit the ANSI brown sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_brown();
 @endcode
 @see fprint_brown()
 @else
 @brief 標準出力 に ANSI 制御列（brown）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_brown();
 @endcode
 @see fprint_brown()
 @endif
 */
void print_brown()        { fprint_brown(stdout); }
/**
 @if en
 @brief Emit the ANSI blue sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_blue();
 @endcode
 @see fprint_blue()
 @else
 @brief 標準出力 に ANSI 制御列（blue）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_blue();
 @endcode
 @see fprint_blue()
 @endif
 */
void print_blue()         { fprint_blue(stdout); }
/**
 @if en
 @brief Emit the ANSI purple sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_purple();
 @endcode
 @see fprint_purple()
 @else
 @brief 標準出力 に ANSI 制御列（purple）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_purple();
 @endcode
 @see fprint_purple()
 @endif
 */
void print_purple()       { fprint_purple(stdout); }
/**
 @if en
 @brief Emit the ANSI cyan sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_cyan();
 @endcode
 @see fprint_cyan()
 @else
 @brief 標準出力 に ANSI 制御列（cyan）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_cyan();
 @endcode
 @see fprint_cyan()
 @endif
 */
void print_cyan()         { fprint_cyan(stdout); }
/**
 @if en
 @brief Emit the ANSI light gray sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_gray();
 @endcode
 @see fprint_light_gray()
 @else
 @brief 標準出力 に ANSI 制御列（light gray）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_gray();
 @endcode
 @see fprint_light_gray()
 @endif
 */
void print_light_gray()   { fprint_light_gray(stdout); }
/**
 @if en
 @brief Emit the ANSI dark gray sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_dark_gray();
 @endcode
 @see fprint_dark_gray()
 @else
 @brief 標準出力 に ANSI 制御列（dark gray）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_dark_gray();
 @endcode
 @see fprint_dark_gray()
 @endif
 */
void print_dark_gray()    { fprint_dark_gray(stdout); }
/**
 @if en
 @brief Emit the ANSI light red sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_red();
 @endcode
 @see fprint_light_red()
 @else
 @brief 標準出力 に ANSI 制御列（light red）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_red();
 @endcode
 @see fprint_light_red()
 @endif
 */
void print_light_red()    { fprint_light_red(stdout); }
/**
 @if en
 @brief Emit the ANSI light green sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_green();
 @endcode
 @see fprint_light_green()
 @else
 @brief 標準出力 に ANSI 制御列（light green）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_green();
 @endcode
 @see fprint_light_green()
 @endif
 */
void print_light_green()  { fprint_light_green(stdout); }
/**
 @if en
 @brief Emit the ANSI yellow sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_yellow();
 @endcode
 @see fprint_yellow()
 @else
 @brief 標準出力 に ANSI 制御列（yellow）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_yellow();
 @endcode
 @see fprint_yellow()
 @endif
 */
void print_yellow()       { fprint_yellow(stdout); }
/**
 @if en
 @brief Emit the ANSI light blue sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_blue();
 @endcode
 @see fprint_light_blue()
 @else
 @brief 標準出力 に ANSI 制御列（light blue）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_blue();
 @endcode
 @see fprint_light_blue()
 @endif
 */
void print_light_blue()   { fprint_light_blue(stdout); }
/**
 @if en
 @brief Emit the ANSI light purple sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_purple();
 @endcode
 @see fprint_light_purple()
 @else
 @brief 標準出力 に ANSI 制御列（light purple）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_purple();
 @endcode
 @see fprint_light_purple()
 @endif
 */
void print_light_purple() { fprint_light_purple(stdout); }
/**
 @if en
 @brief Emit the ANSI light cyan sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_light_cyan();
 @endcode
 @see fprint_light_cyan()
 @else
 @brief 標準出力 に ANSI 制御列（light cyan）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_light_cyan();
 @endcode
 @see fprint_light_cyan()
 @endif
 */
void print_light_cyan()   { fprint_light_cyan(stdout); }
/**
 @if en
 @brief Emit the ANSI white sequence to stdout.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_white();
 @endcode
 @see fprint_white()
 @else
 @brief 標準出力 に ANSI 制御列（white）を出力。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_white();
 @endcode
 @see fprint_white()
 @endif
 */
void print_white()        { fprint_white(stdout); }
/**
 @if en
 @brief Emit the ANSI color sequence to stdout.
 @param[in] color Input color.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 print_color(color);
 @endcode
 @see fprint_color()
 @else
 @brief 標準出力 に ANSI 制御列（color）を出力。
 @param[in] color 入力 color。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 print_color(color);
 @endcode
 @see fprint_color()
 @endif
 */
void print_color(int color){ fprint_color(stdout,color); }

/**
 @if en
 @brief Emit the ANSI ansi sequence to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] d Input d.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_ansi(fp, d);
 @endcode
 @see print.c
 @else
 @brief fp に ANSI 制御列（ansi）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] d 入力 d。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_ansi(fp, d);
 @endcode
 @see print.c
 @endif
 */
void fprint_ansi(FILE *fp, int d)  { fprintf(fp,"\033[%dm",d); }
/**
 @if en
 @brief Emit the ANSI ansi2 sequence to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] d Input d.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_ansi2(fp, d);
 @endcode
 @see print.c
 @else
 @brief fp に ANSI 制御列（ansi2）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] d 入力 d。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_ansi2(fp, d);
 @endcode
 @see print.c
 @endif
 */
void fprint_ansi2(FILE *fp, int d) { fprintf(fp,"\033[1;%dm",d); }
/**
 @if en
 @brief Emit the ANSI reset sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_reset(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（reset）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_reset(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_reset(FILE *fp)        { fprint_ansi(fp,0);  }
/**
 @if en
 @brief Emit the ANSI black sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_black(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（black）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_black(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_black(FILE *fp)        { fprint_ansi(fp,30); }
/**
 @if en
 @brief Emit the ANSI red sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_red(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（red）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_red(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_red(FILE *fp)          { fprint_ansi(fp,31); }
/**
 @if en
 @brief Emit the ANSI green sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_green(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（green）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_green(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_green(FILE *fp)        { fprint_ansi(fp,32); }
/**
 @if en
 @brief Emit the ANSI brown sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_brown(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（brown）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_brown(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_brown(FILE *fp)        { fprint_ansi(fp,33); }
/**
 @if en
 @brief Emit the ANSI blue sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_blue(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（blue）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_blue(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_blue(FILE *fp)         { fprint_ansi(fp,34); }
/**
 @if en
 @brief Emit the ANSI purple sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_purple(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（purple）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_purple(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_purple(FILE *fp)       { fprint_ansi(fp,35); }
/**
 @if en
 @brief Emit the ANSI cyan sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_cyan(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（cyan）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_cyan(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_cyan(FILE *fp)         { fprint_ansi(fp,36); }
/**
 @if en
 @brief Emit the ANSI light gray sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_gray(fp);
 @endcode
 @see fprint_ansi()
 @else
 @brief fp に ANSI 制御列（light gray）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_gray(fp);
 @endcode
 @see fprint_ansi()
 @endif
 */
void fprint_light_gray(FILE *fp)   { fprint_ansi(fp,37); }
/**
 @if en
 @brief Emit the ANSI dark gray sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_dark_gray(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（dark gray）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_dark_gray(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_dark_gray(FILE *fp)    { fprint_ansi2(fp,30); }
/**
 @if en
 @brief Emit the ANSI light red sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_red(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（light red）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_red(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_light_red(FILE *fp)    { fprint_ansi2(fp,31); }
/**
 @if en
 @brief Emit the ANSI light green sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_green(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（light green）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_green(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_light_green(FILE *fp)  { fprint_ansi2(fp,32); }
/**
 @if en
 @brief Emit the ANSI yellow sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_yellow(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（yellow）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_yellow(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_yellow(FILE *fp)       { fprint_ansi2(fp,33); }
/**
 @if en
 @brief Emit the ANSI light blue sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_blue(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（light blue）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_blue(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_light_blue(FILE *fp)   { fprint_ansi2(fp,34); }
/**
 @if en
 @brief Emit the ANSI light purple sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_purple(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（light purple）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_purple(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_light_purple(FILE *fp) { fprint_ansi2(fp,35); }
/**
 @if en
 @brief Emit the ANSI light cyan sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_light_cyan(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（light cyan）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_light_cyan(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_light_cyan(FILE *fp)   { fprint_ansi2(fp,36); }
/**
 @if en
 @brief Emit the ANSI white sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_white(fp);
 @endcode
 @see fprint_ansi2()
 @else
 @brief fp に ANSI 制御列（white）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_white(fp);
 @endcode
 @see fprint_ansi2()
 @endif
 */
void fprint_white(FILE *fp)        { fprint_ansi2(fp,37); }

/**
 @if en
 @brief Emit the ANSI color sequence to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] color Input color.
 @details No stream ownership transfer or numeric rounding. No write status is returned. No return value.
 @code{.c}
 fprint_color(fp, color);
 @endcode
 @see fprint_reset(), fprint_black(), fprint_red(), fprint_green(), fprint_brown()
 @else
 @brief fp に ANSI 制御列（color）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] color 入力 color。
 @details ストリームの所有権移動と丸めなし。書込状態は返さない。 戻り値なし。
 @code{.c}
 fprint_color(fp, color);
 @endcode
 @see fprint_reset(), fprint_black(), fprint_red(), fprint_green(), fprint_brown()
 @endif
 */
void fprint_color(FILE *fp, int color)
{
  switch(color){
  case COLOR_RESET:             fprint_reset(fp);        break;
  case COLOR_BLACK:             fprint_black(fp);        break;
  case COLOR_RED:               fprint_red(fp);          break;
  case COLOR_GREEN:             fprint_green(fp);        break;
  case COLOR_BROWN:             fprint_brown(fp);        break;
  case COLOR_BLUE:              fprint_blue(fp);         break;
  case COLOR_PURPLE:            fprint_purple(fp);       break;
  case COLOR_CYAN:              fprint_cyan(fp);         break;
  case COLOR_LIGHT_GRAY:        fprint_light_gray(fp);   break;
  case COLOR_DARK_GRAY:         fprint_dark_gray(fp);    break;
  case COLOR_LIGHT_RED:         fprint_light_red(fp);    break;
  case COLOR_LIGHT_GREEN:       fprint_light_green(fp);  break;
  case COLOR_YELLOW:            fprint_yellow(fp);       break;
  case COLOR_LIGHT_BLUE:        fprint_light_blue(fp);   break;
  case COLOR_LIGHT_PURPLE:      fprint_light_purple(fp); break;
  case COLOR_LIGHT_CYAN:        fprint_light_cyan(fp);   break;
  case COLOR_WHITE:             fprint_white(fp);        break;
  default:                                               break;
  }
}

///////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Try opening a formatted filename for reading and close the resulting stream.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Try opening a formatted filename for reading and close the resulting stream (int).
 @details Use valid inputs and distinct writable storage. No floating-point rounding. Return expressions include `value`.
 @code{.c}
 int result = file_can_read("%s", "data.bin");
 @endcode
 @see print.c
 @else
 @brief 書式で指定したファイルの読込可否を調べて閉じる。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 書式で指定したファイルの読込可否を調べて閉じる（int）。
 @details 有効な引数を渡し、書き込み領域は分ける。浮動小数点の丸めなし。 戻り式の例は `value`。
 @code{.c}
 int result = file_can_read("%s", "data.bin");
 @endcode
 @see print.c
 @endif
 */
int file_can_read(char* fmt, ...)
{
  int value=0;
  char fname[1025];
  va_list argp;
  FILE *fid;
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"r"))==0){ value=0; }
  else{ value=1; }
  // close file
  if(fid) fclose(fid);
  // done
  return value;
}

//EOF
