/* SpecCosmo standalone runtime: spectral derivatives on an NVIDIA GPU (cuFFT).
 *
 * The physics code's SpecDeriv_SpecGalMethod_<kind> routines call SpecCosmo_SpecDeriv() first
 * (only in the standalone build). It returns 1 if it computed the derivatives itself, and 0 to
 * let the routine run its own FFTW code, which stays the reference implementation. */
#ifndef SPECCOSMO_SPECDERIV_H
#define SPECCOSMO_SPECDERIV_H

#include <stddef.h>
#include "cctk.h"

#ifdef __cplusplus
extern "C" {
#endif

/* kind: "Scalar", "Scalar2", "Vector", "Vector2", "Tensor", "Tensor2", "Tensor_4D", "Tensor2_4D" */
int SpecCosmo_SpecDeriv(const cGH *GH, const char *kind);

/* GPU backend (specderiv_cuda.cu); only present in builds with CUDA. */
int scgpu_init(char *name, int namelen);
double *scgpu_host_alloc(size_t bytes); /* page-locked host memory, NULL on failure */
void scgpu_host_free(double *p);
/* in: nx*ny*nz reals (x fastest). For each output o: axis a[o] (0..2) and b[o] (-1 for a first
 * derivative), out[o] receives nx*ny*nz reals. L: periodic lengths. dealias: drop |k| > N/3. */
int scgpu_derivs(int nx, int ny, int nz, const double L[3], int dealias, const double *in,
                 int nout, const int *a, const int *b, double *const *out);

#ifdef __cplusplus
}
#endif
#endif
