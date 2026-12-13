#ifndef UTIL_STRING_H
#define UTIL_STRING_H
#ifdef __cplusplus
extern "C" {
#endif
int Util_StrCmpi(const char *a, const char *b);
int Util_StrMemCmpi(const char *a, const char *b, unsigned long n);
char *Util_Strdup(const char *s);
int Util_snprintf(char *str, unsigned long count, const char *fmt, ...);
#ifdef __cplusplus
}
#endif
#endif
