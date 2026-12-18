/* SpecCosmo standalone runtime: shell-averaged Fourier power spectra of grid functions.
 *
 * Conventions (the same as the carpet_magnetic_spectrum tool): for a field q on the interior of
 * the periodic grid (N = nx*ny*nz points, box lengths L, volume V), qhat(k) = FFT(q)/N and
 *   shell_power(s) = sum over all signed modes k in shell s of |qhat(k)|^2
 *   power_per_k    = shell_power / dk
 *   P              = V * shell_power / mode_count        (units q^2 length^3)
 *   Delta2         = k_mean^3 P / (2 pi^2)                (power per log k, units q^2)
 * Shell s holds the modes with (s - 1/2) dk <= |k| < (s + 1/2) dk, dk = 2 pi / max(L); the k = 0
 * mode is reported separately. Parseval: sum of all shell powers + |qhat(0)|^2 = mean(q^2) of the
 * transformed field. For a vector field the powers are summed over the components and split into
 * a longitudinal part |k.Vhat|^2/k^2 (compressive; for B it measures div B) and a transverse part.
 *
 * Each process transforms its own z slab with FFTW-MPI (real-to-complex, transposed output), bins
 * its part of the spectrum, and the bins are summed on process 0. Nothing is gathered. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <fftw3-mpi.h>

#include "cctk.h"
#include "cctki_runtime.h"
#include "speccosmo_spectrum.h"

static double kof(int i, int n, double L) { /* signed wavenumber; Nyquist taken positive */
  const double K = 8.0 * atan(1.0);
  return (double)(2 * i <= n ? i : i - n) * K / L;
}

static struct {
  int nx, ny, nz;
  ptrdiff_t n0, n1, alloc;
  double *in;
  fftw_complex *out[6];
  fftw_plan plan[6];
} W;

static int setup(int nx, int ny, int nz) {
  if (W.nx == nx && W.ny == ny && W.nz == nz) return 1;
  for (int c = 0; c < 6; c++) {
    if (W.plan[c]) fftw_destroy_plan(W.plan[c]);
    fftw_free(W.out[c]);
    W.plan[c] = NULL;
    W.out[c] = NULL;
  }
  fftw_free(W.in);
  ptrdiff_t n0, s0, n1, s1;
  W.alloc = fftw_mpi_local_size_3d_transposed(nz, ny, nx / 2 + 1, MPI_COMM_WORLD, &n0, &s0, &n1, &s1);
  W.n0 = n0;
  W.n1 = n1;
  W.in = fftw_alloc_real(2 * (W.alloc ? W.alloc : 1));
  for (int c = 0; c < 3; c++) {
    W.out[c] = fftw_alloc_complex(W.alloc ? W.alloc : 1);
    /* FFTW_ESTIMATE does not touch the arrays; one plan per output array */
    W.plan[c] = fftw_mpi_plan_dft_r2c_3d(nz, ny, nx, W.in, W.out[c], MPI_COMM_WORLD,
                                         FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT);
    if (!W.plan[c]) return 0;
  }
  W.nx = nx;
  W.ny = ny;
  W.nz = nz;
  return 1;
}

/* components 3..5, only for tensor spectra */
static int setup_tensor(void) {
  for (int c = 3; c < 6; c++) {
    if (W.plan[c]) continue;
    W.out[c] = fftw_alloc_complex(W.alloc ? W.alloc : 1);
    W.plan[c] = fftw_mpi_plan_dft_r2c_3d(W.nz, W.ny, W.nx, W.in, W.out[c], MPI_COMM_WORLD,
                                         FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT);
    if (!W.plan[c]) return 0;
  }
  return 1;
}

void SC_SpectrumFree(sc_spectrum_t *s) {
  free(s->k_lower);
  memset(s, 0, sizeof *s);
}

static int spectrum_core(const cGH *GH, const CCTK_REAL *const *fin, int ncomp, int mode, int subtract_mean,
                         sc_spectrum_t *res) {
  memset(res, 0, sizeof *res);
  const int *lsh = GH->cctk_lsh, *ash = GH->cctk_ash, *ng = GH->cctk_nghostzones;
  const int nx = GH->cctk_gsh[0] - 2 * ng[0], ny = GH->cctk_gsh[1] - 2 * ng[1], nz = GH->cctk_gsh[2] - 2 * ng[2];
  if (nx < 2 || ny < 2 || nz < 2) return 0;
  if (!setup(nx, ny, nz)) return 0;
  const int tensor = mode == SC_SPEC_TT;
  if (tensor && (ncomp != 6 || !setup_tensor())) return 0;
  if (lsh[2] - 2 * ng[2] != (int)W.n0 || lsh[0] - 2 * ng[0] != nx || lsh[1] - 2 * ng[1] != ny)
    CCTKi_Fatal("spectrum: the grid's slab is not FFTW's");
  int me;
  MPI_Comm_rank(MPI_COMM_WORLD, &me);
  const double N = (double)nx * ny * nz, pi = 4.0 * atan(1.0);
  double L[3], d[3];
  for (int a = 0; a < 3; a++) d[a] = GH->cctk_delta_space[a];
  L[0] = nx * d[0];
  L[1] = ny * d[1];
  L[2] = nz * d[2];
  const int nh = nx / 2 + 1, pad = 2 * nh;
  const int nin = mode == SC_SPEC_MAGNITUDE ? 1 : ncomp;

  /* pack each component (or |V|) and take the means */
  double sum[6] = {0}, raw2 = 0, an2 = 0, mean[6] = {0};
  for (int c = 0; c < nin; c++) {
    double s = 0, s2 = 0;
    const CCTK_REAL *f[6];
    for (int m = 0; m < ncomp; m++) {
      f[m] = fin[m];
    }
    for (int k = 0; k < (int)W.n0; k++)
      for (int j = 0; j < ny; j++) {
        double *row = W.in + (size_t)pad * ((size_t)j + (size_t)ny * k);
        size_t o = ng[0] + (size_t)ash[0] * ((size_t)(j + ng[1]) + (size_t)ash[1] * (k + ng[2]));
        for (int i = 0; i < nx; i++) {
          double v;
          if (mode == SC_SPEC_MAGNITUDE) {
            v = 0;
            for (int m = 0; m < ncomp; m++) v += f[m][o + i] * f[m][o + i];
            v = sqrt(v);
          } else v = f[c][o + i];
          row[i] = v;
          s += v;
          s2 += v * v;
        }
      }
    double loc[2] = {s, s2}, glob[2];
    MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    sum[c] = glob[0];
    const double wc = tensor && c >= 3 ? 2.0 : 1.0; /* off-diagonal tensor components count twice */
    raw2 += wc * glob[1];
    mean[c] = glob[0] / N;
    /* second pass: subtract the mean and take the mean square of what is transformed (computing it
     * as mean(q^2) - mean^2 would cancel catastrophically when the mean dominates) */
    double a2 = 0;
    for (int k = 0; k < (int)W.n0; k++)
      for (int j = 0; j < ny; j++) {
        double *row = W.in + (size_t)pad * ((size_t)j + (size_t)ny * k);
        for (int i = 0; i < nx; i++) {
          if (subtract_mean) row[i] -= mean[c];
          a2 += row[i] * row[i];
        }
      }
    MPI_Allreduce(MPI_IN_PLACE, &a2, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    an2 += wc * a2;
    fftw_execute(W.plan[c]); /* the input is not needed again: the next component overwrites it */
  }

  /* shells */
  double Lmax = L[0] > L[1] ? L[0] : L[1];
  if (L[2] > Lmax) Lmax = L[2];
  const double dk = 2.0 * pi / Lmax;
  double kny = pi / d[0];
  for (int a = 1; a < 3; a++)
    if (pi / d[a] < kny) kny = pi / d[a];
  const double kcorner = sqrt(pow(pi / d[0], 2) + pow(pi / d[1], 2) + pow(pi / d[2], 2));
  const int nb = (int)floor(kcorner / dk + 0.5) + 2;
  /* per shell: power, longitudinal power, mode count, sum of k (mode-weighted) */
  double *acc = calloc((size_t)4 * nb + 2, sizeof(double)), *tot = calloc((size_t)4 * nb + 2, sizeof(double));
  double dc = 0;
  const double norm = 1.0 / (N * N);
  ptrdiff_t t0, s0, t1, s1; /* which ky this process holds */
  fftw_mpi_local_size_3d_transposed(nz, ny, nh, MPI_COMM_WORLD, &t0, &s0, &t1, &s1);
  for (int jl = 0; jl < (int)W.n1; jl++) {
    const int j = (int)s1 + jl;
    const double ky = kof(j, ny, L[1]);
    for (int k = 0; k < nz; k++) {
      const double kz = kof(k, nz, L[2]);
      for (int i = 0; i < nh; i++) {
        const double kx = (double)i * 2.0 * pi / L[0];
        const double mult = (i == 0 || (nx % 2 == 0 && i == nx / 2)) ? 1.0 : 2.0;
        const size_t q = (size_t)i + (size_t)nh * ((size_t)k + (size_t)nz * jl);
        double p = 0, re_k = 0, im_k = 0;
        if (tensor) { /* transverse-traceless part of the symmetric tensor (xx yy zz xy xz yz) */
          static const int ix[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
          const double k2t = kx * kx + ky * ky + kz * kz;
          double full = 0, tt = 0;
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) {
              const double re = W.out[ix[a][b]][q][0], im = W.out[ix[a][b]][q][1];
              full += re * re + im * im;
            }
          if (k2t > 0) {
            const double kv[3] = {kx, ky, kz}, kn = sqrt(k2t);
            double P[3][3];
            for (int a = 0; a < 3; a++)
              for (int b = 0; b < 3; b++) P[a][b] = (a == b) - kv[a] * kv[b] / (kn * kn);
            for (int part = 0; part < 2; part++) { /* real and imaginary parts separately (P is real) */
              double Q[3][3], PQP[3][3], trPQ = 0;
              for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) Q[a][b] = W.out[ix[a][b]][q][part];
              for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) {
                  double v = 0;
                  for (int c2 = 0; c2 < 3; c2++)
                    for (int d2 = 0; d2 < 3; d2++) v += P[a][c2] * Q[c2][d2] * P[d2][b];
                  PQP[a][b] = v;
                }
              for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) trPQ += P[a][b] * Q[b][a];
              for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) {
                  const double l = PQP[a][b] - 0.5 * P[a][b] * trPQ;
                  tt += l * l;
                }
            }
          }
          p = tt;
          re_k = full - tt; /* reused below as the non-TT power */
          const double km0 = sqrt(k2t);
          if (k2t == 0) { dc += full * norm; continue; }
          const int b0 = (int)floor(km0 / dk + 0.5);
          if (b0 >= nb) continue;
          acc[4 * b0] += mult * p * norm;
          acc[4 * b0 + 1] += mult * re_k * norm;
          acc[4 * b0 + 2] += mult;
          acc[4 * b0 + 3] += mult * km0;
          continue;
        }
        for (int c = 0; c < nin; c++) {
          const double re = W.out[c][q][0], im = W.out[c][q][1];
          p += re * re + im * im;
          const double kc = c == 0 ? kx : c == 1 ? ky : kz;
          re_k += kc * re;
          im_k += kc * im;
        }
        const double k2 = kx * kx + ky * ky + kz * kz, km = sqrt(k2);
        if (k2 == 0) { dc += p * norm; continue; }
        const int b = (int)floor(km / dk + 0.5);
        if (b >= nb) continue; /* cannot happen */
        acc[4 * b] += mult * p * norm;
        if (nin == 3) acc[4 * b + 1] += mult * (re_k * re_k + im_k * im_k) / k2 * norm;
        acc[4 * b + 2] += mult;
        acc[4 * b + 3] += mult * km;
      }
    }
  }
  acc[4 * nb] = dc;
  MPI_Reduce(acc, tot, 4 * nb + 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  free(acc);
  if (me != 0) { free(tot); return 1; }

  /* rank 0: shells 1 .. last occupied */
  int last = 0;
  for (int b = 1; b < nb; b++)
    if (tot[4 * b + 2] > 0) last = b;
  const int ns = last;
  res->nshells = ns;
  res->ncomp = nin > 3 ? 3 : nin;
  res->k_lower = calloc((size_t)11 * (ns ? ns : 1), sizeof(double));
  double *col[11];
  for (int c = 0; c < 11; c++) col[c] = res->k_lower + (size_t)c * ns;
  res->k_upper = col[1];
  res->k_center = col[2];
  res->k_mean = col[3];
  res->mode_count = col[4];
  res->shell_power = col[5];
  res->power_per_k = col[6];
  res->P = col[7];
  res->Delta2 = col[8];
  res->longitudinal = col[9];
  res->trusted = col[10];
  const double V = L[0] * L[1] * L[2];
  double total = tot[4 * nb];
  for (int s = 0; s < ns; s++) {
    const int b = s + 1;
    const double S = tot[4 * b], n = tot[4 * b + 2];
    res->k_lower[s] = (b - 0.5) * dk;
    res->k_upper[s] = (b + 0.5) * dk;
    res->k_center[s] = b * dk;
    res->mode_count[s] = n;
    res->shell_power[s] = S;
    res->power_per_k[s] = S / dk;
    res->longitudinal[s] = tot[4 * b + 1];
    res->trusted[s] = res->k_upper[s] <= kny * (1 + 1e-12);
    if (n > 0) {
      res->k_mean[s] = tot[4 * b + 3] / n;
      res->P[s] = V * S / n;
      res->Delta2[s] = pow(res->k_mean[s], 3) * res->P[s] / (2 * pi * pi);
    } else res->k_mean[s] = res->P[s] = res->Delta2[s] = NAN;
    total += S + (tensor ? tot[4 * b + 1] : 0.0);
  }
  const double ms = an2 / N; /* mean of the transformed field squared */
  res->dk = dk;
  res->k_nyquist = kny;
  res->dc_power = tot[4 * nb];
  res->mean_square = ms;
  res->parseval_error = ms > 0 ? fabs(total - ms) / ms : fabs(total - ms);
  for (int c = 0; c < nin && c < 3; c++) res->mean[c] = mean[c];
  res->mean_square_raw = raw2 / N; /* mean of q^2 (or |V|^2) before subtracting the mean */
  for (int a = 0; a < 3; a++) res->L[a] = L[a];
  res->n[0] = nx;
  res->n[1] = ny;
  res->n[2] = nz;
  (void)sum;
  free(tot);
  return 1;
}

int SC_Spectrum(const cGH *GH, const int *vi, int ncomp, int mode, int subtract_mean, sc_spectrum_t *res) {
  const CCTK_REAL *f[3] = {NULL, NULL, NULL};
  for (int m = 0; m < ncomp && m < 3; m++) {
    f[m] = CCTK_VarDataPtrI(GH, 0, vi[m]);
    if (!f[m]) CCTKi_Fatal("spectrum: %s has no storage", CCTKi_vars[vi[m]].fullname);
  }
  return spectrum_core(GH, f, ncomp, mode, subtract_mean, res);
}

int SC_SpectrumArrays(const cGH *GH, const CCTK_REAL *const *f, int ncomp, int mode, int subtract_mean,
                      sc_spectrum_t *res) {
  return spectrum_core(GH, f, ncomp, mode, subtract_mean, res);
}
