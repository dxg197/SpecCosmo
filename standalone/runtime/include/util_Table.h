#ifndef UTIL_TABLE_H
#define UTIL_TABLE_H
#include "cctk_Types.h"
#include "util_ErrorCodes.h"
#ifdef __cplusplus
extern "C" {
#endif
#define UTIL_TABLE_FLAGS_DEFAULT 0
#define UTIL_TABLE_FLAGS_CASE_INSENSITIVE 1
int Util_TableCreate(int flags);
int Util_TableCreateFromString(const char *string);
int Util_TableDestroy(int handle);
int Util_TableQueryValueInfo(int handle, CCTK_INT *type_code, CCTK_INT *N_elements, const char *key);
int Util_TableDeleteKey(int handle, const char *key);
int Util_TableSetInt(int handle, CCTK_INT value, const char *key);
int Util_TableSetReal(int handle, CCTK_REAL value, const char *key);
int Util_TableSetString(int handle, const char *string, const char *key);
int Util_TableSetIntArray(int handle, int N, const CCTK_INT array[], const char *key);
int Util_TableSetRealArray(int handle, int N, const CCTK_REAL array[], const char *key);
int Util_TableGetInt(int handle, CCTK_INT *value, const char *key);
int Util_TableGetReal(int handle, CCTK_REAL *value, const char *key);
int Util_TableGetString(int handle, int buffer_length, char buffer[], const char *key);
int Util_TableGetIntArray(int handle, int N, CCTK_INT array[], const char *key);
int Util_TableGetRealArray(int handle, int N, CCTK_REAL array[], const char *key);
#ifdef __cplusplus
}
#endif
#endif
