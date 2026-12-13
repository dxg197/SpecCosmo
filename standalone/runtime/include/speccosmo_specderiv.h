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
/* Replaces SpecDeriv_<Kind>_Derivative[2](GH, array) as a whole, copies included; returns 0 when
 * the original routine should run instead. */
int SpecCosmo_SpecDeriv_Direct(const cGH *GH, const char *kind, void *array);
/* MoL_RK_Adapt on the GPU when the physics runs there (gpu.c); returns 0 to run MoL's own code */
int SpecCosmo_RK_Adapt(const cGH *GH, int nvars, const CCTK_INT *var_index, int narrays, CCTK_REAL *temp_diff);
int scgpu_reduce(const double *data, const int lo[3], const int hi[3], const int ash[3], const int lbnd[3],
                 const int gsh[3], int weighted, double res[9]);
int scgpu_rk_adapt(const double *old, const double *upd, const double *err, double *temp_diff, const int lo[3],
                   const int hi[3], const int ash[3]);
void scgpu_prefetch(void *p, size_t bytes, int to_device);
void scgpu_prefetch_wait(void);

/* GPU backend (specderiv_cuda.cu); only present in builds with CUDA. */
int scgpu_init(char *name, int namelen);
double *scgpu_host_alloc(size_t bytes); /* page-locked host memory, NULL on failure */
void scgpu_host_free(double *p);
/* in: nx*ny*nz reals (x fastest). For each output o: axis a[o] (0..2) and b[o] (-1 for a first
 * derivative), out[o] receives nx*ny*nz reals. L: periodic lengths. dealias: drop |k| > N/3. */
/* physics on the GPU: one input in managed memory (Cactus layout lsh/ash/ng); nd derivatives
 * (axes a, b); output o gets derivative which[o], interior only, 0 at ghost points */
int scgpu_direct(const int lsh[3], const int ash[3], const int ng[3], const double L[3], int dealias,
                 const double *in, int nd, const int *a, const int *b, int nout, const int *which,
                 double *const *out);
void *scgpu_managed_alloc(size_t bytes);
void scgpu_managed_free(void *p);
void *scgpu_pool_alloc(size_t bytes);
void scgpu_pool_free(void *p);
int scgpu_lincomb(double *v, double scale, const double *const *src, const double *fact, int n, size_t N);
int scgpu_sync(double *const *vars, int nv, int nx, int ny, int nz, int px, int ngx, int py, int ngy,
               const int *dst, const int *src, int np);
int scgpu_derivs(int nx, int ny, int nz, const double L[3], int dealias, const double *in,
                 int nout, const int *a, const int *b, double *const *out);

#ifdef __cplusplus
}
#endif
#endif
