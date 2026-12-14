/* Shell-averaged power spectra of grid functions (runtime/src/spectrum.c). */
#ifndef SPECCOSMO_SPECTRUM_H
#define SPECCOSMO_SPECTRUM_H

#include "cctk.h"

enum { SC_SPEC_SCALAR = 0, SC_SPEC_VECTOR = 1, SC_SPEC_MAGNITUDE = 2, SC_SPEC_TT = 3 };
/* SC_SPEC_TT: a symmetric tensor, 6 components xx yy zz xy xz yz; shell_power is the power of the
 * transverse-traceless part sum_ij |Lambda_ij,kl q_kl(k)|^2, longitudinal the rest (non-TT). */

typedef struct {
  int nshells, ncomp, n[3];
  double dk, k_nyquist, L[3];
  double mean[3];        /* means of the components (or of |V|) */
  double mean_square;    /* mean of q^2 (sum over components) of the transformed field */
  double mean_square_raw;/* the same before subtracting the mean */
  double dc_power;       /* |qhat(0)|^2 */
  double parseval_error; /* |sum of shell powers + dc - mean_square| / mean_square */
  /* one array per column, nshells each (one allocation, owned by k_lower) */
  double *k_lower, *k_upper, *k_center, *k_mean, *mode_count, *shell_power, *power_per_k, *P, *Delta2,
      *longitudinal, *trusted;
} sc_spectrum_t;

/* Collective. mode SC_SPEC_SCALAR: vi[0]; SC_SPEC_VECTOR: vi[0..2]; SC_SPEC_MAGNITUDE: |V| of
 * vi[0..ncomp-1]. Results on process 0 only. Returns 0 if the grid is unsuitable. */
int SC_Spectrum(const cGH *GH, const int *vi, int ncomp, int mode, int subtract_mean, sc_spectrum_t *res);
/* The same for arrays laid out like grid functions (cctk_ash, ghost zones included). */
int SC_SpectrumArrays(const cGH *GH, const CCTK_REAL *const *f, int ncomp, int mode, int subtract_mean,
                      sc_spectrum_t *res);
void SC_SpectrumFree(sc_spectrum_t *s);

#endif
