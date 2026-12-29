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
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_reset();
 @endcode
 @see libis_fprint_reset()
 @else
 @brief 標準出力に ANSI 制御列（リセット）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_reset();
 @endcode
 @see libis_fprint_reset()
 @endif
 */
void libis_print_reset(void)        { libis_fprint_reset(stdout); }
/**
 @if en
 @brief Emit the ANSI black sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_black();
 @endcode
 @see libis_fprint_black()
 @else
 @brief 標準出力に ANSI 制御列（黒）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_black();
 @endcode
 @see libis_fprint_black()
 @endif
 */
void libis_print_black(void)        { libis_fprint_black(stdout); }
/**
 @if en
 @brief Emit the ANSI red sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_red();
 @endcode
 @see libis_fprint_red()
 @else
 @brief 標準出力に ANSI 制御列（赤）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_red();
 @endcode
 @see libis_fprint_red()
 @endif
 */
void libis_print_red(void)          { libis_fprint_red(stdout); }
/**
 @if en
 @brief Emit the ANSI green sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_green();
 @endcode
 @see libis_fprint_green()
 @else
 @brief 標準出力に ANSI 制御列（緑）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_green();
 @endcode
 @see libis_fprint_green()
 @endif
 */
void libis_print_green(void)        { libis_fprint_green(stdout); }
/**
 @if en
 @brief Emit the ANSI brown sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_brown();
 @endcode
 @see libis_fprint_brown()
 @else
 @brief 標準出力に ANSI 制御列（茶）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_brown();
 @endcode
 @see libis_fprint_brown()
 @endif
 */
void libis_print_brown(void)        { libis_fprint_brown(stdout); }
/**
 @if en
 @brief Emit the ANSI blue sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_blue();
 @endcode
 @see libis_fprint_blue()
 @else
 @brief 標準出力に ANSI 制御列（青）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_blue();
 @endcode
 @see libis_fprint_blue()
 @endif
 */
void libis_print_blue(void)         { libis_fprint_blue(stdout); }
/**
 @if en
 @brief Emit the ANSI purple sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_purple();
 @endcode
 @see libis_fprint_purple()
 @else
 @brief 標準出力に ANSI 制御列（紫）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_purple();
 @endcode
 @see libis_fprint_purple()
 @endif
 */
void libis_print_purple(void)       { libis_fprint_purple(stdout); }
/**
 @if en
 @brief Emit the ANSI cyan sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_cyan();
 @endcode
 @see libis_fprint_cyan()
 @else
 @brief 標準出力に ANSI 制御列（シアン）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_cyan();
 @endcode
 @see libis_fprint_cyan()
 @endif
 */
void libis_print_cyan(void)         { libis_fprint_cyan(stdout); }
/**
 @if en
 @brief Emit the ANSI light gray sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_gray();
 @endcode
 @see libis_fprint_light_gray()
 @else
 @brief 標準出力に ANSI 制御列（明るい灰色）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_gray();
 @endcode
 @see libis_fprint_light_gray()
 @endif
 */
void libis_print_light_gray(void)   { libis_fprint_light_gray(stdout); }
/**
 @if en
 @brief Emit the ANSI dark gray sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_dark_gray();
 @endcode
 @see libis_fprint_dark_gray()
 @else
 @brief 標準出力に ANSI 制御列（暗い灰色）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_dark_gray();
 @endcode
 @see libis_fprint_dark_gray()
 @endif
 */
void libis_print_dark_gray(void)    { libis_fprint_dark_gray(stdout); }
/**
 @if en
 @brief Emit the ANSI light red sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_red();
 @endcode
 @see libis_fprint_light_red()
 @else
 @brief 標準出力に ANSI 制御列（明るい赤）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_red();
 @endcode
 @see libis_fprint_light_red()
 @endif
 */
void libis_print_light_red(void)    { libis_fprint_light_red(stdout); }
/**
 @if en
 @brief Emit the ANSI light green sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_green();
 @endcode
 @see libis_fprint_light_green()
 @else
 @brief 標準出力に ANSI 制御列（明るい緑）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_green();
 @endcode
 @see libis_fprint_light_green()
 @endif
 */
void libis_print_light_green(void)  { libis_fprint_light_green(stdout); }
/**
 @if en
 @brief Emit the ANSI yellow sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_yellow();
 @endcode
 @see libis_fprint_yellow()
 @else
 @brief 標準出力に ANSI 制御列（黄）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_yellow();
 @endcode
 @see libis_fprint_yellow()
 @endif
 */
void libis_print_yellow(void)       { libis_fprint_yellow(stdout); }
/**
 @if en
 @brief Emit the ANSI light blue sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_blue();
 @endcode
 @see libis_fprint_light_blue()
 @else
 @brief 標準出力に ANSI 制御列（明るい青）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_blue();
 @endcode
 @see libis_fprint_light_blue()
 @endif
 */
void libis_print_light_blue(void)   { libis_fprint_light_blue(stdout); }
/**
 @if en
 @brief Emit the ANSI light purple sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_purple();
 @endcode
 @see libis_fprint_light_purple()
 @else
 @brief 標準出力に ANSI 制御列（明るい紫）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_purple();
 @endcode
 @see libis_fprint_light_purple()
 @endif
 */
void libis_print_light_purple(void) { libis_fprint_light_purple(stdout); }
/**
 @if en
 @brief Emit the ANSI light cyan sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_light_cyan();
 @endcode
 @see libis_fprint_light_cyan()
 @else
 @brief 標準出力に ANSI 制御列（明るいシアン）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_light_cyan();
 @endcode
 @see libis_fprint_light_cyan()
 @endif
 */
void libis_print_light_cyan(void)   { libis_fprint_light_cyan(stdout); }
/**
 @if en
 @brief Emit the ANSI white sequence to stdout.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_white();
 @endcode
 @see libis_fprint_white()
 @else
 @brief 標準出力に ANSI 制御列（白）を出力。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_white();
 @endcode
 @see libis_fprint_white()
 @endif
 */
void libis_print_white(void)        { libis_fprint_white(stdout); }
/**
 @if en
 @brief Emit the ANSI color sequence to stdout.
 @param[in] color COLOR_* constant from is_print.h. Unknown values produce no output.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_print_color(color);
 @endcode
 @see libis_fprint_color()
 @else
 @brief 標準出力に ANSI 制御列（指定色）を出力。
 @param[in] color is_print.h の COLOR_* 定数。未定義の値では何も出力しない。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_print_color(color);
 @endcode
 @see libis_fprint_color()
 @endif
 */
void libis_print_color(int color){ libis_fprint_color(stdout,color); }

/**
 @if en
 @brief Write the ANSI SGR sequence with parameter d to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] d ANSI SGR parameter, e.g. 31 for red.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_ansi(fp, d);
 @endcode
 @see print.c
 @else
 @brief fp にパラメータ d の ANSI SGR 制御列を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] d ANSI SGR パラメータ。例えば 31 は赤。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_ansi(fp, d);
 @endcode
 @see print.c
 @endif
 */
void libis_fprint_ansi(FILE *fp, int d)  { fprintf(fp,"\033[%dm",d); }
/**
 @if en
 @brief Write the ANSI SGR sequence with parameters 1 (bold) and d to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] d ANSI SGR parameter, e.g. 31 for red.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_ansi_bold(fp, d);
 @endcode
 @see print.c
 @else
 @brief fp にパラメータ 1（太字）と d の ANSI SGR 制御列を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] d ANSI SGR パラメータ。例えば 31 は赤。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_ansi_bold(fp, d);
 @endcode
 @see print.c
 @endif
 */
void libis_fprint_ansi_bold(FILE *fp, int d) { fprintf(fp,"\033[1;%dm",d); }
/**
 @if en
 @brief Emit the ANSI reset sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_reset(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（リセット）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_reset(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_reset(FILE *fp)        { libis_fprint_ansi(fp,0);  }
/**
 @if en
 @brief Emit the ANSI black sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_black(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（黒）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_black(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_black(FILE *fp)        { libis_fprint_ansi(fp,30); }
/**
 @if en
 @brief Emit the ANSI red sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_red(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（赤）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_red(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_red(FILE *fp)          { libis_fprint_ansi(fp,31); }
/**
 @if en
 @brief Emit the ANSI green sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_green(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（緑）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_green(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_green(FILE *fp)        { libis_fprint_ansi(fp,32); }
/**
 @if en
 @brief Emit the ANSI brown sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_brown(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（茶）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_brown(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_brown(FILE *fp)        { libis_fprint_ansi(fp,33); }
/**
 @if en
 @brief Emit the ANSI blue sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_blue(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（青）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_blue(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_blue(FILE *fp)         { libis_fprint_ansi(fp,34); }
/**
 @if en
 @brief Emit the ANSI purple sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_purple(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（紫）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_purple(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_purple(FILE *fp)       { libis_fprint_ansi(fp,35); }
/**
 @if en
 @brief Emit the ANSI cyan sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_cyan(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（シアン）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_cyan(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_cyan(FILE *fp)         { libis_fprint_ansi(fp,36); }
/**
 @if en
 @brief Emit the ANSI light gray sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_gray(fp);
 @endcode
 @see libis_fprint_ansi()
 @else
 @brief fp に ANSI 制御列（明るい灰色）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_gray(fp);
 @endcode
 @see libis_fprint_ansi()
 @endif
 */
void libis_fprint_light_gray(FILE *fp)   { libis_fprint_ansi(fp,37); }
/**
 @if en
 @brief Emit the ANSI dark gray sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_dark_gray(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（暗い灰色）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_dark_gray(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_dark_gray(FILE *fp)    { libis_fprint_ansi_bold(fp,30); }
/**
 @if en
 @brief Emit the ANSI light red sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_red(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（明るい赤）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_red(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_light_red(FILE *fp)    { libis_fprint_ansi_bold(fp,31); }
/**
 @if en
 @brief Emit the ANSI light green sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_green(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（明るい緑）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_green(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_light_green(FILE *fp)  { libis_fprint_ansi_bold(fp,32); }
/**
 @if en
 @brief Emit the ANSI yellow sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_yellow(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（黄）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_yellow(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_yellow(FILE *fp)       { libis_fprint_ansi_bold(fp,33); }
/**
 @if en
 @brief Emit the ANSI light blue sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_blue(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（明るい青）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_blue(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_light_blue(FILE *fp)   { libis_fprint_ansi_bold(fp,34); }
/**
 @if en
 @brief Emit the ANSI light purple sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_purple(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（明るい紫）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_purple(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_light_purple(FILE *fp) { libis_fprint_ansi_bold(fp,35); }
/**
 @if en
 @brief Emit the ANSI light cyan sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_light_cyan(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（明るいシアン）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_light_cyan(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_light_cyan(FILE *fp)   { libis_fprint_ansi_bold(fp,36); }
/**
 @if en
 @brief Emit the ANSI white sequence to fp.
 @param[in] fp Open stream retained by caller.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_white(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @else
 @brief fp に ANSI 制御列（白）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_white(fp);
 @endcode
 @see libis_fprint_ansi_bold()
 @endif
 */
void libis_fprint_white(FILE *fp)        { libis_fprint_ansi_bold(fp,37); }

/**
 @if en
 @brief Emit the ANSI color sequence to fp.
 @param[in] fp Open stream retained by caller.
 @param[in] color COLOR_* constant from is_print.h. Unknown values produce no output.
 @details The display depends on the terminal. No return value. Check the stream for errors. The caller retains ownership.
 @code{.c}
 libis_fprint_color(fp, color);
 @endcode
 @see libis_fprint_reset(), libis_fprint_black(), libis_fprint_red(), libis_fprint_green(), libis_fprint_brown()
 @else
 @brief fp に ANSI 制御列（指定色）を出力。
 @param[in] fp 呼出側が管理するストリーム。
 @param[in] color is_print.h の COLOR_* 定数。未定義の値では何も出力しない。
 @details 表示は端末の設定に依存する。戻り値はなく、エラーはストリームで確認する。所有権は呼出側に残る。
 @code{.c}
 libis_fprint_color(fp, color);
 @endcode
 @see libis_fprint_reset(), libis_fprint_black(), libis_fprint_red(), libis_fprint_green(), libis_fprint_brown()
 @endif
 */
void libis_fprint_color(FILE *fp, int color)
{
  switch(color){
  case COLOR_RESET:             libis_fprint_reset(fp);        break;
  case COLOR_BLACK:             libis_fprint_black(fp);        break;
  case COLOR_RED:               libis_fprint_red(fp);          break;
  case COLOR_GREEN:             libis_fprint_green(fp);        break;
  case COLOR_BROWN:             libis_fprint_brown(fp);        break;
  case COLOR_BLUE:              libis_fprint_blue(fp);         break;
  case COLOR_PURPLE:            libis_fprint_purple(fp);       break;
  case COLOR_CYAN:              libis_fprint_cyan(fp);         break;
  case COLOR_LIGHT_GRAY:        libis_fprint_light_gray(fp);   break;
  case COLOR_DARK_GRAY:         libis_fprint_dark_gray(fp);    break;
  case COLOR_LIGHT_RED:         libis_fprint_light_red(fp);    break;
  case COLOR_LIGHT_GREEN:       libis_fprint_light_green(fp);  break;
  case COLOR_YELLOW:            libis_fprint_yellow(fp);       break;
  case COLOR_LIGHT_BLUE:        libis_fprint_light_blue(fp);   break;
  case COLOR_LIGHT_PURPLE:      libis_fprint_light_purple(fp); break;
  case COLOR_LIGHT_CYAN:        libis_fprint_light_cyan(fp);   break;
  case COLOR_WHITE:             libis_fprint_white(fp);        break;
  default:                                               break;
  }
}

///////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Try opening a formatted filename for reading and close the resulting stream.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return 1 if the file opened for reading, 0 otherwise. The close status is ignored.
 @details Use "%s" for a literal path. A formatting error or a path longer than 1024 bytes triggers LIBIS_FAIL before opening the file.
 @code{.c}
 int result = libis_file_can_read("%s", "data.bin");
 @endcode
 @see print.c
 @else
 @brief 書式で指定したファイルの読込可否を調べて閉じる。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 読み込み用に開けた場合は 1、それ以外は 0。クローズの成否は判定しない。
 @details ファイル名は書式 "%s" の引数として渡せる。書式展開が失敗するか、展開後のパスが 1024 バイトを超えると、ファイルを開く前に LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_file_can_read("%s", "data.bin");
 @endcode
 @see print.c
 @endif
 */
int libis_file_can_read(char* fmt, ...)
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
