/* SpecCosmo standalone runtime: spectral derivatives.
 *
 * SpecGRMHD differentiates with SpecDeriv_<Kind>_Derivative[2](GH, array): it copies the input
 * components into the grid functions temp_phi0<S>, SpecDeriv_SpecGalMethod_<Kind> packs them into
 * the FFTW slab layout in place (Slab_Transfer), transforms them with complex FFTW-MPI transforms,
 * multiplies by i k_a or -k_a k_b (k = 0 at the Nyquist frequency), drops |k| > N/3 along the
 * differentiated directions (except Tensor2_4D), transforms back and unpacks, and
 * SpecDeriv_Write_<Kind> copies the results into the output components: interior points get the
 * derivative, ghost points 0.
 *
 * This file can do the same faster, selected once per run (choose_mode):
 *  - engine (the default on the CPU): SpecCosmo_SpecDeriv_Direct replaces the whole
 *    SpecDeriv_<Kind>_Derivative[2] call. Which components go where is read from the C code by
 *    tools/specderiv_tables.py (specderiv_tables.h). Real-to-complex FFTW-MPI transforms on every
 *    process's own z slab, one forward transform per input, spectrum kept transposed.
 *  - GPU, physics on the CPU (several processes): SpecCosmo_SpecDeriv replaces
 *    SpecDeriv_SpecGalMethod_<Kind>; process 0 gathers each field, cuFFT transforms the whole grid
 *    and the derivatives are scattered back.
 *  - GPU with the physics (one process, gpu.c): like the engine, but packing, cuFFT and writing the
 *    outputs all happen on the GPU, on managed memory.
 *  - SPECCOSMO_DERIV=original: SpecGRMHD's own routines.
 * SPECCOSMO_GPU=0 never uses the GPU, =1 requires it. SPECCOSMO_DERIV_TIMING=1 prints a summary.
 * The results agree with the original routines to round-off (different FFT algorithms). */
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

/* src[i] == NULL would write zeros to the outputs of in[i] (no kind needs that at present). */
static const kind_t KINDS[] = {
    {"Scalar", 1, 1, 1, {""}, {""}},
    {"Scalar2", 2, 1, 1, {""}, {""}},
    {"Vector", 1, 1, 3, {"x", "y", "z"}, {"x", "y", "z"}},
    {"Vector2", 2, 1, 3, {"x", "y", "z"}, {"x", "y", "z"}},
    {"Tensor", 1, 1, 9, {"xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"},
     {"xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"}},
    {"Tensor2", 2, 1, 6, {"xx", "xy", "xz", "yy", "yz", "zz"}, {"xx", "xy", "xz", "yy", "yz", "zz"}},
    {"Tensor_4D", 1, 1, 10, {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"},
     {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"}},
    {"Tensor2_4D", 2, 0, 10, {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"},
     {"tt", "tx", "ty", "tz", "xx", "xy", "xz", "yy", "yz", "zz"}},
};
static const char *DNAME[9] = {"1", "2", "3", "11", "22", "33", "12", "13", "23"};
static const int DA[9] = {0, 1, 2, 0, 1, 2, 0, 0, 1};
static const int DB[9] = {-1, -1, -1, 0, 1, 2, 1, 2, 2};

/* ORIGINAL: SpecGRMHD's own FFTW-MPI routines. ENGINE: FFTW-MPI real-to-complex, on the CPU (the
 * default without a GPU). GPU: the physics on the CPU, derivatives of the whole grid on the GPU of
 * process 0 (several processes). GPU_FULL: the physics on the GPU too (one process, gpu.c), so the
 * derivatives work on GPU memory directly. */
enum { MODE_ORIGINAL = 0, MODE_ENGINE = 1, MODE_GPU = 2, MODE_GPU_FULL = 3 };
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
  if (CCTKi_gpu_physics) mode = MODE_GPU_FULL;
  else if (!off && me == 0 && scgpu_init(name, sizeof name)) mode = MODE_GPU;
#else
  (void)off;
#endif
  if (mode == MODE_ORIGINAL && !env_is(e, "original", "fftw-c2c", "off")) mode = MODE_ENGINE;
  if (e && *e && !env_is(e, "original", "fftw-c2c", "off") && !env_is(e, "engine", "auto", "default"))
    CCTKi_Fatal("SPECCOSMO_DERIV=%s: use \"engine\" (default) or \"original\"", e);
  MPI_Bcast(&mode, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (getenv("SPECCOSMO_DERIV_TIMING") && CCTKi_grid.rank == 0) atexit(print_timing);
  if (force && mode != MODE_GPU && mode != MODE_GPU_FULL) {
#ifdef SPECCOSMO_CUDA
    CCTKi_Fatal("SPECCOSMO_GPU=1 but no usable NVIDIA GPU was found");
#else
    CCTKi_Fatal("SPECCOSMO_GPU=1 but this build of SpecCosmo has no GPU support");
#endif
  }
  if (mode == MODE_GPU_FULL)
    CCTK_VInfo("SpecDeriv", "spectral derivatives on the GPU (cuFFT), with the physics");
  else if (mode == MODE_GPU)
    CCTK_VInfo("SpecDeriv", "spectral derivatives on the GPU: %s (cuFFT); the physics runs on the CPU%s", name,
               CCTKi_grid.nprocs > 1 ? " (run with one MPI process to put it on the GPU too)" : "");
  else if (mode == MODE_ENGINE)
    CCTK_VInfo("SpecDeriv", "spectral derivatives: FFTW-MPI real-to-complex engine");
  else
    CCTK_VInfo("SpecDeriv", "spectral derivatives: original FFTW-MPI routines (SPECCOSMO_DERIV=original)");
}

/* ---------------------------------------------------------------- FFTW-MPI r2c engine (CPU) */
static double kval(int i, int n, double L) {
  const double K = 8.0 * atan(1.0);
  if (2 * i < n) return (double)i * K / L;
  if (2 * i > n) return (double)(i - n) * K / L;
  return 0.0; /* Nyquist */
}
static int band(int i, int n) { return 3 * i > n && 3 * i < 2 * n; } /* N/3 < i < 2N/3 */

/* Distributed: every process passes its own z slab (local_n0 planes of nx*ny, x fastest) and gets
 * its slab of each derivative back. The spectrum is kept transposed (y distributed), which saves
 * the two global transposes a normal-order transform would do. */
static void mpi_derivs(int nx, int ny, int nz, ptrdiff_t local_n0, const double L[3], int dealias,
                       const double *in, int nout, const int *a, const int *b, double *const *out) {
  static int pn[3];
  static fftw_plan pf, pb;
  static double *rin, *rout;
  static fftw_complex *hat, *tmp;
  static ptrdiff_t ln0, ln1, l1s;
  const int nh = nx / 2 + 1;
  if (pn[0] != nx || pn[1] != ny || pn[2] != nz) {
    ptrdiff_t l0s;
    if (pf) { fftw_destroy_plan(pf); fftw_destroy_plan(pb); fftw_free(rin); fftw_free(rout); fftw_free(hat); fftw_free(tmp); }
    ptrdiff_t alloc = fftw_mpi_local_size_3d_transposed(nz, ny, nh, MPI_COMM_WORLD, &ln0, &l0s, &ln1, &l1s);
    if (alloc < 1) alloc = 1;
    rin = fftw_alloc_real(2 * (size_t)alloc); rout = fftw_alloc_real(2 * (size_t)alloc);
    hat = fftw_alloc_complex((size_t)alloc); tmp = fftw_alloc_complex((size_t)alloc);
    if (!rin || !rout || !hat || !tmp) CCTKi_Fatal("SpecDeriv: out of memory for FFTW buffers");
    pf = fftw_mpi_plan_dft_r2c_3d(nz, ny, nx, rin, hat, MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT);
    pb = fftw_mpi_plan_dft_c2r_3d(nz, ny, nx, tmp, rout, MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_IN);
    if (!pf || !pb) CCTKi_Fatal("SpecDeriv: FFTW could not plan the %d x %d x %d transforms", nx, ny, nz);
    pn[0] = nx; pn[1] = ny; pn[2] = nz;
  }
  if (ln0 != local_n0)
    CCTKi_Fatal("SpecDeriv: FFTW real-to-complex slabs (%td planes) differ from the grid's (%td)", ln0, local_n0);
  const size_t pad = 2 * (size_t)nh; /* real rows are padded to 2*(nx/2+1) */
  for (ptrdiff_t k = 0; k < local_n0; k++)
    for (int j = 0; j < ny; j++)
      memcpy(rin + pad * ((size_t)j + (size_t)ny * k), in + (size_t)nx * ((size_t)j + (size_t)ny * k), sizeof(double) * nx);
  fftw_execute(pf);
  const double norm = (double)((ptrdiff_t)nx * ny * nz);
  const int n[3] = {nx, ny, nz};
  for (int o = 0; o < nout; o++) {
    for (ptrdiff_t jl = 0; jl < ln1; jl++)
      for (int k = 0; k < nz; k++)
        for (int i = 0; i < nh; i++) {
          size_t q = (size_t)i + (size_t)nh * ((size_t)k + (size_t)nz * jl);
          int idx[3] = {i, (int)(l1s + jl), k};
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
    for (ptrdiff_t k = 0; k < local_n0; k++)
      for (int j = 0; j < ny; j++) {
        const double *r = rout + pad * ((size_t)j + (size_t)ny * k);
        double *d = out[o] + (size_t)nx * ((size_t)j + (size_t)ny * k);
        for (int i = 0; i < nx; i++) d[i] = r[i] / norm;
      }
  }
}

/* ---------------------------------------------------------------- whole SpecDeriv_<Kind>_Derivative */
typedef struct { signed char p[4]; const char *s; } sd_in_t;
typedef struct { signed char p[4]; int d, in; } sd_out_t;
typedef struct {
  const char *kind;
  int depth, nin;
  const sd_in_t *in;
  int nout;
  const sd_out_t *out;
} sd_kind_t;
#include "specderiv_tables.h"

static void lengths(const cGH *GH, double L[3]);

/* array[p0][p1]... of a CCTK_REAL **, ***, **** or ***** */
static CCTK_REAL *walk(void *base, const signed char *p, int depth) {
  void *q = base;
  for (int l = 0; l < depth; l++) q = ((void **)q)[p[l]];
  return (CCTK_REAL *)q;
}

static int sd_order_dealias(const char *kind, int *dealias) {
  for (size_t t = 0; t < sizeof KINDS / sizeof KINDS[0]; t++)
    if (!strcmp(KINDS[t].kind, kind)) { *dealias = KINDS[t].dealias; return KINDS[t].order; }
  return 0;
}

int SpecCosmo_SpecDeriv_Direct(const cGH *GH, const char *kind, void *array) {
  if (mode < 0) choose_mode();
  if (mode != MODE_ENGINE && mode != MODE_GPU_FULL) return 0;
  const sd_kind_t *S = NULL;
  for (size_t t = 0; t < sizeof SD_KINDS / sizeof SD_KINDS[0]; t++)
    if (!strcmp(SD_KINDS[t].kind, kind)) S = &SD_KINDS[t];
  int dealias = 0;
  if (!S || !sd_order_dealias(kind, &dealias)) return 0;
  double T0 = MPI_Wtime(), T;
  n_calls++;

  const int *lsh = GH->cctk_lsh, *ash = GH->cctk_ash, *ng = GH->cctk_nghostzones;
  int nx = GH->cctk_gsh[0] - 2 * ng[0], ny = GH->cctk_gsh[1] - 2 * ng[1], nz = GH->cctk_gsh[2] - 2 * ng[2];
  ptrdiff_t local_n0, local_0_start;
  fftw_mpi_local_size_3d(nz, ny, nx, MPI_COMM_WORLD, &local_n0, &local_0_start);
  if (lsh[0] - 2 * ng[0] != nx || lsh[1] - 2 * ng[1] != ny || lsh[2] - 2 * ng[2] != (int)local_n0)
    CCTKi_Fatal("SpecDeriv: the grid's slab (%d x %d x %d interior points) is not FFTW's (%d x %d x %td): "
                "spectral derivatives need driver::decomposition = \"fftw-slab\" (the default), or a process "
                "count that divides the %d interior z points evenly",
                lsh[0] - 2 * ng[0], lsh[1] - 2 * ng[1], lsh[2] - 2 * ng[2], nx, ny, local_n0, nz);
  double L[3];
  lengths(GH, L);

#ifdef SPECCOSMO_CUDA
  static int gpu_direct = -1; /* SPECCOSMO_GPU_DIRECT=0: the CPU engine on GPU memory, for testing */
  if (gpu_direct < 0) gpu_direct = !env_is(getenv("SPECCOSMO_GPU_DIRECT"), "0", "off", "no");
  if (mode == MODE_GPU_FULL && gpu_direct) {
    for (int s = 0; s < S->nin; s++) {
      int need[9] = {0}, slot[9], a[9], b[9], n = 0, which[90], m = 0;
      double *out[90];
      for (int o = 0; o < S->nout; o++)
        if (S->out[o].in == s) need[S->out[o].d] = 1;
      for (int d = 0; d < 9; d++)
        if (need[d]) { slot[d] = n; a[n] = DA[d]; b[n] = DB[d]; n++; }
      if (!n) continue;
      for (int o = 0; o < S->nout; o++)
        if (S->out[o].in == s) { which[m] = slot[S->out[o].d]; out[m++] = walk(array, S->out[o].p, S->depth); }
      T = MPI_Wtime();
      if (!scgpu_direct(lsh, ash, ng, L, dealias, walk(array, S->in[s].p, S->depth), n, a, b, m, which, out))
        CCTKi_Fatal("SpecDeriv: GPU computation failed");
      t_fft += MPI_Wtime() - T;
    }
    t_all += MPI_Wtime() - T0;
    return 1;
  }
#endif
  static double *slab, *dslab[9];
  static size_t slab_n;
  size_t nloc = (size_t)nx * ny * (size_t)local_n0;
  if (slab_n != nloc) {
    free(slab);
    for (int d = 0; d < 9; d++) free(dslab[d]);
    slab = malloc(sizeof(double) * (nloc ? nloc : 1));
    for (int d = 0; d < 9; d++) dslab[d] = malloc(sizeof(double) * (nloc ? nloc : 1));
    if (!slab || !dslab[8]) CCTKi_Fatal("SpecDeriv: out of memory");
    slab_n = nloc;
  }
  for (int s = 0; s < S->nin; s++) {
    /* the derivatives this input is needed for */
    int need[9] = {0}, a[9], b[9], n = 0;
    double *res[9];
    for (int o = 0; o < S->nout; o++)
      if (S->out[o].in == s) need[S->out[o].d] = 1;
    for (int d = 0; d < 9; d++)
      if (need[d]) { a[n] = DA[d]; b[n] = DB[d]; res[n] = dslab[d]; n++; }
    if (!n) continue;
    T = MPI_Wtime();
    const CCTK_REAL *src = walk(array, S->in[s].p, S->depth);
    for (int k = 0; k < (int)local_n0; k++)
      for (int j = 0; j < ny; j++)
        memcpy(slab + (size_t)nx * ((size_t)j + (size_t)ny * k),
               src + ng[0] + (size_t)ash[0] * ((size_t)(j + ng[1]) + (size_t)ash[1] * (k + ng[2])), sizeof(double) * nx);
    t_slab += MPI_Wtime() - T;
    T = MPI_Wtime();
    mpi_derivs(nx, ny, nz, local_n0, L, dealias, slab, n, a, b, res);
    t_fft += MPI_Wtime() - T;
    T = MPI_Wtime();
    for (int o = 0; o < S->nout; o++) {
      if (S->out[o].in != s) continue;
      CCTK_REAL *dst = walk(array, S->out[o].p, S->depth);
      const double *r = dslab[S->out[o].d];
      for (int k = 0; k < lsh[2]; k++)
        for (int j = 0; j < lsh[1]; j++) {
          CCTK_REAL *row = dst + (size_t)ash[0] * ((size_t)j + (size_t)ash[1] * k);
          int in_kj = k >= ng[2] && k < lsh[2] - ng[2] && j >= ng[1] && j < lsh[1] - ng[1];
          if (!in_kj) { memset(row, 0, sizeof(CCTK_REAL) * lsh[0]); continue; }
          memset(row, 0, sizeof(CCTK_REAL) * ng[0]);
          memcpy(row + ng[0], r + (size_t)nx * ((size_t)(j - ng[1]) + (size_t)ny * (k - ng[2])), sizeof(double) * nx);
          memset(row + ng[0] + nx, 0, sizeof(CCTK_REAL) * (lsh[0] - ng[0] - nx));
        }
    }
    t_slab += MPI_Wtime() - T;
  }
  t_all += MPI_Wtime() - T0;
  return 1;
}

/* ---------------------------------------------------------------- driver */
/* buffers on process 0 that collect whole fields: page-locked for the GPU (faster copies) */
static double *hostalloc(size_t n) {
  double *p = NULL;
#ifdef SPECCOSMO_CUDA
  if ((mode == MODE_GPU || mode == MODE_GPU_FULL) && (p = scgpu_host_alloc(n * sizeof(double)))) return p;
#endif
  p = malloc(n * sizeof(double));
  if (!p) CCTKi_Fatal("SpecDeriv: out of memory (%zu values)", n);
  return p;
}
static void hostfree(double *p) {
  if (!p) return;
#ifdef SPECCOSMO_CUDA
  if (mode == MODE_GPU || mode == MODE_GPU_FULL) { scgpu_host_free(p); return; }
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
  /* the grid does not change during a run: reduce once (the original does this on every call) */
  static double cache[3], key[6];
  double now[6] = {GH->cctk_gsh[0], GH->cctk_gsh[1], GH->cctk_gsh[2], GH->cctk_delta_space[0],
                   GH->cctk_delta_space[1], GH->cctk_delta_space[2]};
  if (!memcmp(now, key, sizeof now)) { memcpy(L, cache, sizeof cache); return; }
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
  memcpy(cache, L, sizeof cache);
  memcpy(key, now, sizeof now);
}

int SpecCosmo_SpecDeriv(const cGH *GH, const char *kind) {
  if (mode < 0) choose_mode();
  if (mode == MODE_ORIGINAL) return 0;
  const int gpu = mode == MODE_GPU || mode == MODE_GPU_FULL;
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
  if (P > 1 && gpu) {
    cnt = malloc(sizeof(int) * (size_t)P); dsp = malloc(sizeof(int) * (size_t)P);
    MPI_Allgather(&nloc, 1, MPI_INT, cnt, 1, MPI_INT, MPI_COMM_WORLD);
    for (int r = 0, o = 0; r < P; r++) { dsp[r] = o; o += cnt[r]; }
  }
  size_t N = (size_t)nx * ny * nz;
  static double *full_in, *full_out[90];
  static size_t full_N;
  if (P > 1 && gpu && me == 0 && full_N != N) { /* grid changed (or first call): drop old buffers */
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
    if (mode == MODE_ENGINE) { /* distributed: no gathering */
      T = MPI_Wtime();
      mpi_derivs(nx, ny, nz, local_n0, L, K->dealias, in, n, a, b, out);
      t_fft += MPI_Wtime() - T;
      continue;
    }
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
      if (gpu) {
#ifdef SPECCOSMO_CUDA
        if (!scgpu_derivs(nx, ny, nz, L, K->dealias, in, n, a, b, res)) CCTKi_Fatal("SpecDeriv: GPU computation failed");
#endif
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
