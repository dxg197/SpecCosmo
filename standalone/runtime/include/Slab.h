/* Slab_Transfer: same interface as CactusNumerical/Slab */
#ifndef SLAB_H
#define SLAB_H
#include "cctk.h"
#ifdef __cplusplus
extern "C" {
#endif
struct slabinfo {
  int gsh, lbnd, lsh, ash, lbbox, ubbox, nghostzones;
  int off, str, len;
};
struct xferinfo {
  struct slabinfo src, dst;
  int xpose;
  int flip;
};
int Slab_Transfer(cGH const *cctkGH, int dim, struct xferinfo const *xferinfo, int options,
                  int srctype, void const *srcptr, int dsttype, void *dstptr);
int Slab_MultiTransfer(cGH const *cctkGH, int dim, struct xferinfo const *xferinfo, int options, int nvars,
                       int const *srctypes, void const *const *srcptrs, int const *dsttypes, void *const *dstptrs);
#ifdef __cplusplus
}
#endif
#endif
