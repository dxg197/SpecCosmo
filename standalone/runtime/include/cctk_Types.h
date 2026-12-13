/* SpecCosmo standalone runtime: Cactus-compatible basic types */
#ifndef CCTK_TYPES_H
#define CCTK_TYPES_H

#define CCTK_VARIABLE_VOID      100
#define CCTK_VARIABLE_BYTE      110
#define CCTK_VARIABLE_INT       120
#define CCTK_VARIABLE_INT4      123
#define CCTK_VARIABLE_REAL      130
#define CCTK_VARIABLE_REAL8     132
#define CCTK_VARIABLE_COMPLEX   140
#define CCTK_VARIABLE_CHAR      150
#define CCTK_VARIABLE_STRING    151
#define CCTK_VARIABLE_POINTER   160

#ifndef FCODE
#include <stddef.h>
#include <stdint.h>
typedef double        CCTK_REAL;
typedef double        CCTK_REAL8;
typedef int           CCTK_INT;
typedef int           CCTK_INT4;
typedef unsigned char CCTK_BYTE;
typedef char          CCTK_CHAR;
typedef void         *CCTK_POINTER;
typedef const void   *CCTK_POINTER_TO_CONST;
typedef const char   *CCTK_STRING;
typedef void        (*CCTK_FPOINTER)(void);
typedef double _Complex CCTK_COMPLEX;
typedef double _Complex CCTK_COMPLEX16;
#endif
#endif
