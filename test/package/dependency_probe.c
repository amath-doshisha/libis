/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef _WIN32
#define _GNU_SOURCE
#include <dlfcn.h>
#else
#include <windows.h>
#include <tlhelp32.h>
#endif
#include <string.h>
#include <stdio.h>

/* Run the existing 36 checks in the same process that reports the providers. */
#define main precision_main
#include "../numerical/precision.c"
#undef main

static int provider(const char *library, const char *symbol)
{
#ifdef _WIN32
    MODULEENTRY32W item;
    HANDLE snapshot = CreateToolhelp32Snapshot(TH32CS_SNAPMODULE, GetCurrentProcessId());
    int found = 0;
    if (snapshot == INVALID_HANDLE_VALUE) return 0;
    item.dwSize = sizeof item;
    if (Module32FirstW(snapshot, &item)) {
        do {
            if (GetProcAddress(item.hModule, symbol)) {
                char file[4096];
                if (WideCharToMultiByte(CP_UTF8, 0, item.szExePath, -1, file,
                                        sizeof file, NULL, NULL)) {
                    printf("PATH\t%s\t%s\n", library, file);
                    ++found;
                }
            }
        } while (Module32NextW(snapshot, &item));
    }
    CloseHandle(snapshot);
    return found == 1;
#else
    Dl_info info;
    void *address = dlsym(RTLD_DEFAULT, symbol);
    if (!address || !dladdr(address, &info) || !info.dli_fname) return 0;
    printf("PATH\t%s\t%s\n", library, info.dli_fname);
    return 1;
#endif
}

int main(void)
{
    char header[64];
    snprintf(header, sizeof header, "%d.%d.%d", __GNU_MP_VERSION,
             __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL);
    printf("VERSION\tgmp\t%s\t%s\n", header, gmp_version);
    printf("VERSION\tmpfr\t%s\t%s\n", MPFR_VERSION_STRING, mpfr_get_version());
    if (strcmp(header, gmp_version) || strcmp(MPFR_VERSION_STRING, mpfr_get_version())) return 1;
    if (!provider("gmp", "__gmpz_init") || !provider("mpfr", "mpfr_get_version")) return 2;
    return precision_main();
}
