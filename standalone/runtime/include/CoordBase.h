#ifndef COORDBASE_H
#define COORDBASE_H
#include "cctk.h"
CCTK_INT Coord_CoordHandle(const cGH *GH, const char *coordname, const char *systemname);
CCTK_INT Coord_SystemHandle(const cGH *GH, const char *systemname);
#endif
