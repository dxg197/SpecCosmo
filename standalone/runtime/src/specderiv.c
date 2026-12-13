/* SpecCosmo standalone runtime: spectral derivatives on the GPU (or with FFTW r2c, for testing).
 *
 * Each SpecDeriv_SpecGalMethod_<kind> routine of SpecGRMHD takes the grid functions
 * temp_phi0<S> and writes their spectral derivatives into temp_phi<D><S>, with D = 1, 2, 3 (first
 * derivatives along x, y, z) and, for the "2" kinds, D = 11, 22, 33, 12, 13, 23. It packs the
 * inputs into the FFTW slab layout in place with Slab_Transfer, multiplies the Fourier transform
 * by i k_a or -k_a k_b (with k = 0 at the Nyquist frequency), drops |k| > N/3 along the
 * differentiated directions (except Tensor2_4D), and unpacks the results in place again.
 *
 * This file does the same: the same Slab_Transfer calls (so the arrays, ghost points included,
 * are left as by the original), the same k vectors and grid lengths, and real-to-complex
 * transforms in between, on the GPU (cuFFT) or, with SPECCOSMO_DERIV=engine, with FFTW.
 *
 * With several MPI processes every process keeps its z slab (and does the rest of the right-hand
 * side on its own core); process 0 gathers each field, transforms the whole grid and scatters
 * the derivatives back. Only process 0 uses the GPU.
 *
 * Selection, made once: SPECCOSMO_GPU=0 never uses the GPU, =1 requires it, unset uses it when
 * this build has CUDA and process 0 finds a GPU. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <fftw3-mpi.h>

#include "cctk.h"
#include "cctki_runtime.h"
#include "Slab.h"
#include "speccosmo_specderiv.h"

typedef struct {
  const char *kind;
  int order, dealias, nin;
  const char *in[10];  /* suffixes S of temp_phi0<S> */
  const char *src[10]; /* which input's transform the outputs of in[i] are computed from */
} kind_t;

/* Tensor: the original's backward transforms for yx, zx, zy reuse the xy, xz, yz buffers, so the
 * yx, zx, zy outputs are the zeros their own buffers were initialized with, and the derivatives of
 * those components come out as zero. To give the same results this engine writes zeros there too
 * (src = NULL). */
static const kind_t KINDS[] = {
    {"Scalar", 1, 1, 1, {""}, {""}},
    {"Scalar2", 2, 1, 1, {""}, {""}},
    {"Vector", 1, 1, 3, {"x", "y", "z"}, {"x", "y", "z"}},
    {"Vector2", 2, 1, 3, {"x", "y", "z"}, {"x", "y", "z"}},
    {"Tensor", 1, 1, 9, {"xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"},
     {"xx", "xy", "xz", NULL, "yy", "yz", NULL, NULL, "zz"}},
    {"Tensor2", 2, 1, 6, {"xx", "xy", "xz", "yy", "yz", "zz"}, {"xx", "xy", "xz", "yy", "yz", "zz"}},
    {"Tensor_4D", 1, 1, 10, {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"},
     {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"}},
    {"Tensor2_4D", 2, 0, 10, {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"},
     {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"}},
};
static const char *DNAME[9] = {"1", "2", "3", "11", "22", "33", "12", "13", "23"};
static const int DA[9] = {0, 1, 2, 0, 1, 2, 0, 0, 1};
static const int DB[9] = {-1, -1, -1, 0, 1, 2, 1, 2, 2};

enum { MODE_ORIGINAL = 0, MODE_ENGINE = 1, MODE_GPU = 2 };
static int mode = -1;

/* SPECCOSMO_DERIV_TIMING=1: process 0 prints where the time went when the program ends */
static double t_all, t_slab, t_comm, t_fft;
static long n_calls;
static void print_timing(void) {
  if (n_calls)
    fprintf(stderr, "SpecDeriv timing (process 0): %ld calls, %.2f s: packing %.2f s, gather/scatter %.2f s, "
                    "transforms incl. copies %.2f s, other %.2f s\n",
            n_calls, t_all, t_slab, t_comm, t_fft, t_all - t_slab - t_comm - t_fft);
}

static int env_is(const char *v, const char *a, const char *b, const char *c) {
  return v && (!strcasecmp(v, a) || !strcasecmp(v, b) || !strcasecmp(v, c));
}

static void choose_mode(void) {
  const char *g = getenv("SPECCOSMO_GPU"), *e = getenv("SPECCOSMO_DERIV");
  int force = env_is(g, "1", "on", "yes"), off = env_is(g, "0", "off", "no");
  int me = CCTKi_grid.rank;
  char name[256] = "";
  mode = MODE_ORIGINAL;
#ifdef SPECCOSMO_CUDA
  if (!off && me == 0 && scgpu_init(name, sizeof name)) mode = MODE_GPU;
#else
  (void)off;
#endif
  if (mode == MODE_ORIGINAL && env_is(e, "engine", "engine", "engine")) mode = MODE_ENGINE;
  MPI_Bcast(&mode, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (getenv("SPECCOSMO_DERIV_TIMING") && CCTKi_grid.rank == 0) atexit(print_timing);
  if (force && mode != MODE_GPU) {
#ifdef SPECCOSMO_CUDA
    CCTKi_Fatal("SPECCOSMO_GPU=1 but no usable NVIDIA GPU was found");
#else
    CCTKi_Fatal("SPECCOSMO_GPU=1 but this build of SpecCosmo has no GPU support");
#endif
  }
  if (mode == MODE_GPU)
    CCTK_VInfo("SpecDeriv", "spectral derivatives on the GPU: %s (cuFFT)", name);
  else if (mode == MODE_ENGINE)
    CCTK_VInfo("SpecDeriv", "spectral derivatives with the FFTW r2c engine (SPECCOSMO_DERIV=engine)");
}

/* ---------------------------------------------------------------- FFTW r2c engine (testing) */
static double kval(int i, int n, double L) {
  const double K = 8.0 * atan(1.0);
  if (2 * i < n) return (double)i * K / L;
  if (2 * i > n) return (double)(i - n) * K / L;
  return 0.0; /* Nyquist */
}
static int band(int i, int n) { return 3 * i > n && 3 * i < 2 * n; } /* N/3 < i < 2N/3 */

static int cpu_derivs(int nx, int ny, int nz, const double L[3], int dealias, const double *in,
                      int nout, const int *a, const int *b, double *const *out) {
  static int pn[3];
  static fftw_plan pf, pb;
  static double *rin, *rout;
  static fftw_complex *hat, *tmp;
  int nh = nx / 2 + 1;
  size_t N = (size_t)nx * ny * nz, H = (size_t)nh * ny * nz;
  if (pn[0] != nx || pn[1] != ny || pn[2] != nz) {
    if (pf) { fftw_destroy_plan(pf); fftw_destroy_plan(pb); fftw_free(rin); fftw_free(rout); fftw_free(hat); fftw_free(tmp); }
    rin = fftw_alloc_real(N); rout = fftw_alloc_real(N);
    hat = fftw_alloc_complex(H); tmp = fftw_alloc_complex(H);
    pf = fftw_plan_dft_r2c_3d(nz, ny, nx, rin, hat, FFTW_ESTIMATE);
    pb = fftw_plan_dft_c2r_3d(nz, ny, nx, tmp, rout, FFTW_ESTIMATE);
    pn[0] = nx; pn[1] = ny; pn[2] = nz;
  }
  memcpy(rin, in, N * sizeof(double));
  fftw_execute(pf);
  const double norm = (double)((ptrdiff_t)nx * ny * nz);
  for (int o = 0; o < nout; o++) {
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++)
        for (int i = 0; i < nh; i++) {
          size_t q = (size_t)i + (size_t)nh * ((size_t)j + (size_t)ny * k);
          int idx[3] = {i, j, k}, n[3] = {nx, ny, nz};
          double ka = kval(idx[a[o]], n[a[o]], L[a[o]]);
          double re = hat[q][0], im = hat[q][1];
          if (dealias && (band(idx[a[o]], n[a[o]]) || (b[o] >= 0 && band(idx[b[o]], n[b[o]])))) {
            tmp[q][0] = tmp[q][1] = 0.0;
          } else if (b[o] < 0) {
            tmp[q][0] = -ka * im; tmp[q][1] = ka * re;
          } else {
            double f = -1.0 * ka * kval(idx[b[o]], n[b[o]], L[b[o]]);
            tmp[q][0] = f * re; tmp[q][1] = f * im;
          }
        }
    fftw_execute(pb);
    for (size_t q = 0; q < N; q++) out[o][q] = rout[q] / norm;
  }
  return 1;
}

/* ---------------------------------------------------------------- driver */
/* buffers on process 0 that collect whole fields: page-locked for the GPU (faster copies) */
static double *hostalloc(size_t n) {
  double *p = NULL;
#ifdef SPECCOSMO_CUDA
  if (mode == MODE_GPU && (p = scgpu_host_alloc(n * sizeof(double)))) return p;
#endif
  p = malloc(n * sizeof(double));
  if (!p) CCTKi_Fatal("SpecDeriv: out of memory (%zu values)", n);
  return p;
}
static void hostfree(double *p) {
  if (!p) return;
#ifdef SPECCOSMO_CUDA
  if (mode == MODE_GPU) { scgpu_host_free(p); return; }
#endif
  free(p);
}

static CCTK_REAL *gf(const cGH *GH, const char *prefix, const char *suffix) {
  char name[64];
  snprintf(name, sizeof name, "SpecGRMHD::%s%s", prefix, suffix);
  int vi = CCTK_VarIndex(name);
  if (vi < 0) CCTKi_Fatal("SpecDeriv: no grid function %s", name);
  return (CCTK_REAL *)CCTK_VarDataPtrI(GH, 0, vi);
}

static void slab_info(const cGH *GH, ptrdiff_t local_n0, ptrdiff_t local_0_start, struct xferinfo *in,
                      struct xferinfo *out) {
  /* exactly as in SpecDeriv_*.c: info1 Cactus -> FFTW layout, info2 FFTW -> Cactus layout */
  const int *gsh = GH->cctk_gsh, *ng = GH->cctk_nghostzones;
  for (int d = 0; d < 3; d++) {
    struct slabinfo cactus, fftw;
    cactus.gsh = gsh[d]; cactus.lbnd = GH->cctk_lbnd[d]; cactus.lsh = GH->cctk_lsh[d];
    cactus.ash = GH->cctk_ash[d]; cactus.lbbox = GH->cctk_bbox[2 * d]; cactus.ubbox = GH->cctk_bbox[2 * d + 1];
    cactus.nghostzones = ng[d];
    fftw.gsh = gsh[d];
    fftw.lbnd = d < 2 ? ng[d] : (int)local_0_start + ng[2];
    fftw.lsh = fftw.ash = d < 2 ? gsh[d] - 2 * ng[d] : (int)local_n0;
    fftw.lbbox = GH->cctk_bbox[2 * d]; fftw.ubbox = GH->cctk_bbox[2 * d + 1];
    fftw.nghostzones = 0;
    cactus.off = fftw.off = 0;
    cactus.len = fftw.len = gsh[d];
    cactus.str = fftw.str = 1;
    in[d].src = cactus; in[d].dst = fftw; in[d].xpose = d; in[d].flip = 0;
    out[d].src = fftw; out[d].dst = cactus; out[d].xpose = d; out[d].flip = 0;
  }
}

static void lengths(const cGH *GH, double L[3]) {
  static const char *c[3] = {"grid::x", "grid::y", "grid::z"};
  int hmax = CCTK_ReductionHandle("maximum"), hmin = CCTK_ReductionHandle("minimum");
  for (int d = 0; d < 3; d++) {
    CCTK_REAL mx = 0, mn = 0, dx = GH->cctk_delta_space[d] / GH->cctk_levfac[d];
    CCTK_Reduce(GH, -1, hmax, 1, CCTK_VARIABLE_REAL, &mx, 1, CCTK_VarIndex(c[d]));
    CCTK_Reduce(GH, -1, hmin, 1, CCTK_VARIABLE_REAL, &mn, 1, CCTK_VarIndex(c[d]));
    mn = mn + 0.5 * dx * (2 * GH->cctk_nghostzones[d] - 1);
    mx = mx - 0.5 * dx * (2 * GH->cctk_nghostzones[d] - 1);
    L[d] = mx - mn;
  }
}

int SpecCosmo_SpecDeriv(const cGH *GH, const char *kind) {
  if (mode < 0) choose_mode();
  if (mode == MODE_ORIGINAL) return 0;
  const kind_t *K = NULL;
  for (size_t t = 0; t < sizeof KINDS / sizeof KINDS[0]; t++)
    if (!strcmp(KINDS[t].kind, kind)) K = &KINDS[t];
  if (!K) return 0;
  double T0 = MPI_Wtime(), T;
  n_calls++;

  int nx = GH->cctk_gsh[0] - 2 * GH->cctk_nghostzones[0];
  int ny = GH->cctk_gsh[1] - 2 * GH->cctk_nghostzones[1];
  int nz = GH->cctk_gsh[2] - 2 * GH->cctk_nghostzones[2];
  ptrdiff_t local_n0, local_0_start;
  fftw_mpi_local_size_3d(nz, ny, nx, MPI_COMM_WORLD, &local_n0, &local_0_start);
  struct xferinfo info1[3], info2[3];
  slab_info(GH, local_n0, local_0_start, info1, info2);
  double L[3];
  lengths(GH, L);

  T = MPI_Wtime();
  for (int s = 0; s < K->nin; s++) {
    CCTK_REAL *p = gf(GH, "temp_phi0", K->in[s]);
    Slab_Transfer(GH, 3, info1, -1, CCTK_VARIABLE_REAL, p, CCTK_VARIABLE_REAL, p);
  }
  t_slab += MPI_Wtime() - T;
  int nd = K->order == 1 ? 3 : 9;
  int P = CCTKi_grid.nprocs, me = CCTKi_grid.rank;
  int nloc = nx * ny * (int)local_n0;
  int *cnt = NULL, *dsp = NULL;
  if (P > 1) {
    cnt = malloc(sizeof(int) * (size_t)P); dsp = malloc(sizeof(int) * (size_t)P);
    MPI_Allgather(&nloc, 1, MPI_INT, cnt, 1, MPI_INT, MPI_COMM_WORLD);
    for (int r = 0, o = 0; r < P; r++) { dsp[r] = o; o += cnt[r]; }
  }
  size_t N = (size_t)nx * ny * nz;
  static double *full_in, *full_out[90];
  static size_t full_N;
  if (P > 1 && me == 0 && full_N != N) { /* grid changed (or first call): drop old buffers */
    hostfree(full_in); full_in = NULL;
    for (int o = 0; o < 90; o++) { hostfree(full_out[o]); full_out[o] = NULL; }
    full_N = N;
  }

  for (int s = 0; s < K->nin; s++) {
    /* transform input s once; compute every output whose source it is (for Tensor, xy also
     * gives the yx outputs) */
    int a[90], b[90], n = 0;
    double *out[90];
    if (!K->src[s]) continue;
    for (int t = 0; t < K->nin; t++) {
      if (!K->src[t] || strcmp(K->src[t], K->in[s])) continue;
      for (int d = 0; d < nd; d++) {
        char pre[16];
        snprintf(pre, sizeof pre, "temp_phi%s", DNAME[d]);
        a[n] = DA[d]; b[n] = DB[d];
        out[n++] = gf(GH, pre, K->in[t]);
      }
    }
    if (!n) continue;
    const double *in = gf(GH, "temp_phi0", K->in[s]);
    double **res = out;
    if (P > 1) {
      if (me == 0 && !full_in) full_in = hostalloc(N);
      if (me == 0)
        for (int o = 0; o < n; o++)
          if (!full_out[o]) full_out[o] = hostalloc(N);
      T = MPI_Wtime();
      MPI_Gatherv(in, nloc, MPI_DOUBLE, full_in, cnt, dsp, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      t_comm += MPI_Wtime() - T;
      in = full_in;
      res = full_out;
    }
    T = MPI_Wtime();
    if (me == 0) {
      if (mode == MODE_GPU) {
#ifdef SPECCOSMO_CUDA
        if (!scgpu_derivs(nx, ny, nz, L, K->dealias, in, n, a, b, res)) CCTKi_Fatal("SpecDeriv: GPU computation failed");
#endif
      } else {
        cpu_derivs(nx, ny, nz, L, K->dealias, in, n, a, b, res);
      }
    }
    t_fft += MPI_Wtime() - T;
    T = MPI_Wtime();
    if (P > 1)
      for (int o = 0; o < n; o++)
        MPI_Scatterv(full_out[o], cnt, dsp, MPI_DOUBLE, out[o], nloc, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    t_comm += MPI_Wtime() - T;
  }
  free(cnt); free(dsp);
  for (int t = 0; t < K->nin; t++)
    if (!K->src[t])
      for (int d = 0; d < nd; d++) { /* see KINDS: zero, as the original */
        char pre[16];
        snprintf(pre, sizeof pre, "temp_phi%s", DNAME[d]);
        memset(gf(GH, pre, K->in[t]), 0, sizeof(CCTK_REAL) * (size_t)nloc);
      }
  T = MPI_Wtime();
  for (int t = 0; t < K->nin; t++)
    for (int d = 0; d < nd; d++) {
      char pre[16];
      snprintf(pre, sizeof pre, "temp_phi%s", DNAME[d]);
      CCTK_REAL *p = gf(GH, pre, K->in[t]);
      Slab_Transfer(GH, 3, info2, -1, CCTK_VARIABLE_REAL, p, CCTK_VARIABLE_REAL, p);
    }
  t_slab += MPI_Wtime() - T;
  t_all += MPI_Wtime() - T0;
  return 1;
}
