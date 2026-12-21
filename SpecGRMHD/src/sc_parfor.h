/* Loops over grid points that the SpecCosmo standalone build can run on an NVIDIA GPU.
 *
 *   SC_LOOP3(k, k0, k1, j, j0, j1, i, i0, i1)
 *   {
 *     ... body for one point ...
 *   }
 *   SC_LOOP3_END
 *
 * is exactly  for (k = k0; k < k1; k++) for (j = j0; j < j1; j++) for (i = i0; i < i1; i++) {...}
 * in the Cactus build and in every CPU build. In a CUDA build of the standalone program it runs the
 * body once per point on the GPU when the GPU is in use; each point then works on its own copies
 * of the function's local variables, so a body must not rely on values left by another point.
 * SC_HD marks helper functions the body calls (they are compiled for the GPU as well). */
#ifndef SC_PARFOR_H
#define SC_PARFOR_H

#if defined(SPECCOSMO_STANDALONE) && defined(__CUDACC__)
#include "speccosmo_gpu.h"
#else
#define SC_HD
#define SC_LOOP3(k, k0, k1, j, j0, j1, i, i0, i1)                                                     \
  for (k = (k0); k < (k1); k++)                                                                     \
    for (j = (j0); j < (j1); j++)                                                                   \
      for (i = (i0); i < (i1); i++)
#define SC_LOOP3_END
#endif

#endif
