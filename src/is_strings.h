/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_STRINGS_H
#define IS_STRINGS_H

#include<stdarg.h>

typedef struct {
  int id;
  char **str;
  int n;
} strings;

strings* libis_strings_new(int n);
strings* libis_strings_new_str(char *str[], char *skip);
strings* libis_strings_new_clone(strings *src);
int libis_strings_size(strings *str);
char *libis_strings_at(strings *str, int i);
void libis_strings_del_str(strings *list);
strings* libis_strings_del(strings *list);
void libis_strings_reset(strings *list, int n, char **str);
void libis_strings_resize(strings *list, int n);
int libis_strings_index(strings *list, char *str);
void libis_strings_print(strings *list);
void libis_strings_put(strings *list, char *name);
void libis_strings_item_del(strings *list, int n);
void libis_strings_item_set(strings *list, int n, char *str, char *skip);
void libis_strings_item_replace(strings *list, int k, strings *list2);
strings* libis_strings_split(char *str, char *sep, char *mask_begin, char *mask_end, char *skip);
strings* libis_strings_split_mask(char *str, char *mask_begin, char *mask_end, char *skip);
strings* libis_strings_split_path(char *str, char *suffix);
strings* libis_strings_split_number(char *s);
int libis_strings_cmp(strings *f, strings *g);
char *libis_str_create_mask(char *s, char *mask_begin, char *mask_end);
int libis_str_has_any_char(char *s, char *c);

char *libis_char_new(char *str, char *skip);
char *libis_char_del(char *p);
char *libis_char_clone(char *str);
char *libis_char_renew(char *old_str, char *str, char *skip);
char *libis_char_renew_sprintf(char *old, char *skip, char* fmt, ...);
char *libis_char_cat(char *str_old, char *str_append);
int libis_char_cmp(char *a, char *b);
int libis_char_eq(char *a, char *b);
int libis_char_match_any(char c, char *str, int *pos);
int libis_str_match(char *s, char *p0, char *mask_begin, char *mask_end);

strings *libis_strings_split_complex_interval_parts(char *str);

#endif
