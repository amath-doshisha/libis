/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_PROG_OPTIONS_H
#define LIBIS_PROG_OPTIONS_H

#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline int cli_help(const char *arg)
{
  return !strcmp(arg,"-h") || !strcmp(arg,"-help") || !strcmp(arg,"--help");
}

static inline int cli_integer(const char *option, const char *arg, int low, int high)
{
  char *end;
  errno=0;
  long value=strtol(arg,&end,10);
  if(errno==ERANGE || end==arg || *end || value<low || value>high){
    fprintf(stderr,"%s: expected an integer in [%d, %d], got '%s'.\n",option,low,high,arg);
    exit(EXIT_FAILURE);
  }
  return (int)value;
}

#endif
