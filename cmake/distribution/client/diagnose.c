/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#if defined(LIBIS_PROVIDER_CHECK) && defined(__linux__)
#define _GNU_SOURCE
#endif
#include <isys.h>
#include <stdio.h>
#include <string.h>
#include "kit.h"

#ifdef LIBIS_PROVIDER_CHECK
#ifdef _WIN32
#include <windows.h>
static int provider(const char *name, const void *symbol)
{
    HMODULE module;
    char path[32768];
    if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
            GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT, (LPCSTR)symbol, &module) ||
            !GetModuleFileNameA(module,path,sizeof(path))) return 0;
    printf("%s provider %s\n",name,module==GetModuleHandleA(NULL)?"embedded":path);
    return 1;
}
#else
#include <dlfcn.h>
static int provider(const char *name, const void *symbol)
{
    Dl_info library, executable;
    if (!dladdr(symbol,&library) || !dladdr((const void *)provider,&executable)) return 0;
    printf("%s provider %s\n",name,library.dli_fbase==executable.dli_fbase?"embedded":library.dli_fname);
    return 1;
}
#endif
#endif

int main(void)
{
#ifdef LIBIS_PROVIDER_CHECK
    if (!provider("GMP",(const void *)mpz_init) ||
        !provider("MPFR",(const void *)mpfr_get_version)) return 1;
#endif
    char gmp_header[64];
    snprintf(gmp_header, sizeof gmp_header, "%d.%d.%d",
             __GNU_MP_VERSION, __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL);
    printf("libis binary %s package %s\nTarget %s, built with %s\n", KIT_SOURCE,
           KIT_PACKAGE, KIT_TARGET, KIT_COMPILER);
    printf("Consumer %s\nArchive %s\n", CLIENT_COMPILER, KIT_ARCHIVE);
    printf("GMP header %s runtime %s link %s\n", gmp_header, gmp_version, KIT_GMP);
    printf("MPFR header %s runtime %s link %s\n", MPFR_VERSION_STRING, mpfr_get_version(), KIT_MPFR);
    rmulti *x = libis_rallocate_prec(128);
    int ok = mpfr_get_prec(x) == 128 && !strcmp(gmp_header, gmp_version)
             && !strcmp(MPFR_VERSION_STRING, mpfr_get_version());
    libis_rmfree(x);
    if (!ok) fprintf(stderr, "Check GMP/MPFR headers, link inputs and runtime search path.\n");
    return !ok;
}
