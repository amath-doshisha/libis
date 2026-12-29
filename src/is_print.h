/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_PRINT_H
#define IS_PRINT_H

#include <stdio.h>

enum { COLOR_RESET=0, COLOR_BLACK, COLOR_DARK_GRAY, COLOR_LIGHT_GRAY, COLOR_WHITE,
       COLOR_RED,    COLOR_LIGHT_RED,  COLOR_GREEN,  COLOR_LIGHT_GREEN, COLOR_BROWN,
       COLOR_BLUE,   COLOR_LIGHT_BLUE, COLOR_PURPLE, COLOR_LIGHT_PURPLE,
       COLOR_CYAN,   COLOR_LIGHT_CYAN, COLOR_YELLOW
};

void libis_print_reset(void);
void libis_print_black(void);
void libis_print_red(void);
void libis_print_green(void);
void libis_print_brown(void);
void libis_print_blue(void);
void libis_print_purple(void);
void libis_print_cyan(void);
void libis_print_light_gray(void);
void libis_print_dark_gray(void);
void libis_print_light_red(void);
void libis_print_light_green(void);
void libis_print_yellow(void);
void libis_print_light_blue(void);
void libis_print_light_purple(void);
void libis_print_light_cyan(void);
void libis_print_white(void);
void libis_print_color(int color);

void libis_fprint_ansi(FILE *fp, int d);
void libis_fprint_ansi_bold(FILE *fp, int d);
void libis_fprint_reset(FILE *fp);
void libis_fprint_black(FILE *fp);
void libis_fprint_red(FILE *fp);
void libis_fprint_green(FILE *fp);
void libis_fprint_brown(FILE *fp);
void libis_fprint_blue(FILE *fp);
void libis_fprint_purple(FILE *fp);
void libis_fprint_cyan(FILE *fp);
void libis_fprint_light_gray(FILE *fp);
void libis_fprint_dark_gray(FILE *fp);
void libis_fprint_light_red(FILE *fp);
void libis_fprint_light_green(FILE *fp);
void libis_fprint_yellow(FILE *fp);
void libis_fprint_light_blue(FILE *fp);
void libis_fprint_light_purple(FILE *fp);
void libis_fprint_light_cyan(FILE *fp);
void libis_fprint_white(FILE *fp);
void libis_fprint_color(FILE *fp, int color);

int libis_file_can_read(char* fmt, ...);

#endif
