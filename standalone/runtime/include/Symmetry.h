#ifndef SYMMETRY_H
#define SYMMETRY_H
#include "cctk.h"
/* The standalone driver only supports grid::domain = full, so these are no-ops
   that only validate the variable names. */
int SetCartSymVI(cGH *GH, int *sym, int vi);
int SetCartSymVN(cGH *GH, int *sym, const char *vn);
int SetCartSymGI(cGH *GH, int *sym, int gi);
int SetCartSymGN(cGH *GH, int *sym, const char *gn);
#endif
