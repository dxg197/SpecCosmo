/* SpecCosmo standalone runtime: whether the physics runs on an NVIDIA GPU, and the memory for it.
 *
 * With one MPI process, a CUDA build and a GPU, the SC_LOOP3 loops of SpecGRMHD run on the GPU
 * (see speccosmo_gpu.h) and the spectral derivatives stay there (specderiv.c). Everything those
 * loops touch must then be reachable from the GPU: grid-function storage, the cGH and the arrays
 * the physics code allocates itself all come from CUDA managed memory. With several processes the
 * physics stays on the CPU and only the derivatives may use the GPU (specderiv.c).
 *
 * SPECCOSMO_GPU=0 keeps everything on the CPU; SPECCOSMO_GPU_PHYSICS=0 keeps the physics on the
 * CPU but still lets the derivatives use the GPU (for comparisons). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#include "cctk.h"
#include "cctki_runtime.h"
#include "speccosmo_specderiv.h"

int CCTKi_gpu_physics = 0;
int CCTKi_gpu_loops = 0; /* the ported loops run as GPU kernels (SPECCOSMO_GPU_LOOPS=0: on the CPU, for testing) */

static int env_off(const char *name) {
  const char *v = getenv(name);
  return v && (!strcasecmp(v, "0") || !strcasecmp(v, "off") || !strcasecmp(v, "no"));
}

void CCTKi_ChooseGpuPhysics(int nprocs) {
#ifdef SPECCOSMO_CUDA
  char name[256] = "";
  if (env_off("SPECCOSMO_GPU") || env_off("SPECCOSMO_GPU_PHYSICS")) return;
  if (nprocs != 1) return;
  if (!scgpu_init(name, sizeof name)) return;
  CCTKi_gpu_physics = 1;
  CCTKi_gpu_loops = !env_off("SPECCOSMO_GPU_LOOPS");
  printf("INFO (GPU): the physics runs on the GPU: %s\n", name);
  fflush(stdout);
#else
  (void)nprocs;
#endif
}

/* the managed blocks holding grid data, for the bulk moves */
static struct { void *p; size_t n; } *blocks;
static int nblocks, capblocks;

void *CCTKi_DataAlloc(size_t bytes) {
  void *p = NULL;
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) {
    p = scgpu_managed_alloc(bytes);
    if (!p) CCTKi_Fatal("out of GPU memory (%zu bytes more)", bytes);
    if (nblocks == capblocks) {
      capblocks = capblocks ? 2 * capblocks : 1024;
      blocks = realloc(blocks, sizeof *blocks * (size_t)capblocks);
    }
    blocks[nblocks].p = p;
    blocks[nblocks++].n = bytes;
    return p;
  }
#endif
  if (posix_memalign(&p, 64, bytes ? bytes : 1) != 0 || !p) return NULL;
  return p;
}

void CCTKi_DataFree(void *p) {
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) {
    for (int i = 0; i < nblocks; i++)
      if (blocks[i].p == p) { blocks[i] = blocks[--nblocks]; break; }
    scgpu_managed_free(p);
    return;
  }
#endif
  free(p);
}

void *CCTKi_GpuMalloc(size_t bytes) {
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) {
    void *p = scgpu_pool_alloc(bytes);
    if (!p) CCTKi_Fatal("out of GPU memory (%zu bytes more)", bytes);
    return p;
  }
#endif
  return malloc(bytes);
}

void CCTKi_GpuFree(void *p) {
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) { scgpu_pool_free(p); return; }
#endif
  free(p);
}

void CCTKi_GpuLoopFailed(const char *file, int line, const char *what) {
  CCTKi_Fatal("GPU: the loop at %s:%d failed: %s", file, line, what);
}

/* SPECCOSMO_GPU_LOOPS_ONLY="Evolution-BSSN.c:120,Evolution-MHD.c" (testing): only the loops whose
 * "file:line" contains one of the comma-separated strings run on the GPU, the others on the CPU */
int CCTKi_GpuLoopSelected(const char *file, int line) {
  static const char *sel = (const char *)-1;
  if (sel == (const char *)-1) sel = getenv("SPECCOSMO_GPU_LOOPS_ONLY");
  if (!sel || !*sel) return 1;
  const char *base = strrchr(file, '/');
  char key[512], tok[256];
  snprintf(key, sizeof key, "%s:%d", base ? base + 1 : file, line);
  for (const char *p = sel; *p;) {
    size_t n = strcspn(p, ",");
    if (n && n < sizeof tok) {
      memcpy(tok, p, n); tok[n] = 0;
      if (strstr(key, tok)) return 1;
    }
    p += n + (p[n] == ',');
  }
  return 0;
}

/* SPECCOSMO_GPU_PREFETCH=0 (testing): leave the data where it is and let it migrate on demand */
static int prefetch_on(void) {
  static int on = -1;
  if (on < 0) on = CCTKi_gpu_physics && !env_off("SPECCOSMO_GPU_PREFETCH");
  return on;
}
void CCTKi_GpuDataToHost(void) {
#ifdef SPECCOSMO_CUDA
  if (!prefetch_on()) return;
  for (int i = 0; i < nblocks; i++) scgpu_prefetch(blocks[i].p, blocks[i].n, 0);
  scgpu_prefetch_wait();
#endif
}
void CCTKi_GpuDataToDevice(void) {
#ifdef SPECCOSMO_CUDA
  if (!prefetch_on()) return;
  for (int i = 0; i < nblocks; i++) scgpu_prefetch(blocks[i].p, blocks[i].n, 1);
  scgpu_prefetch_wait();
#endif
}

/* reduce.c: a real grid function's reduction on the GPU (0 = do it on the CPU) */
int CCTKi_GpuReduce(const cGH *GH, const double *data, const int lo[3], const int hi[3], int weighted, double res[9]) {
#ifdef SPECCOSMO_CUDA
  static int on = -1;
  if (on < 0) on = CCTKi_gpu_physics && !env_off("SPECCOSMO_GPU_REDUCE");
  if (!on) return 0;
  return scgpu_reduce(data, lo, hi, GH->cctk_ash, GH->cctk_lbnd, GH->cctk_gsh, weighted, res);
#else
  (void)GH; (void)data; (void)lo; (void)hi; (void)weighted; (void)res;
  return 0;
#endif
}

/* MoL_RK_Adapt: for each evolved grid function it overwrites the whole interior of temp_diff, so
 * only the last one decides the result; compute that one on the GPU (0 = run MoL's own loops) */
int SpecCosmo_RK_Adapt(const cGH *GH, int nvars, const CCTK_INT *var_index, int narrays, CCTK_REAL *temp_diff) {
#ifdef SPECCOSMO_CUDA
  static int on = -1;
  if (on < 0) on = CCTKi_gpu_physics && !env_off("SPECCOSMO_GPU_RKADAPT");
  if (!on || narrays > 0 || nvars <= 0) return 0;
  int lo[3], hi[3];
  for (int d = 0; d < 3; d++) { lo[d] = GH->cctk_nghostzones[d]; hi[d] = GH->cctk_lsh[d] - GH->cctk_nghostzones[d]; }
  const int last = nvars - 1, vi = var_index[last];
  const double *old = CCTK_VarDataPtrI(GH, 1, vi), *upd = CCTK_VarDataPtrI(GH, 0, vi);
  const double *err = CCTK_VarDataPtrI(GH, last, CCTK_FirstVarIndex("MOL::ERRORESTIMATE"));
  if (!old || !upd || !err || !temp_diff) return 0;
  if (!scgpu_rk_adapt(old, upd, err, temp_diff, lo, hi, GH->cctk_ash)) CCTKi_Fatal("MoL_RK_Adapt on the GPU failed");
  return 1;
#else
  (void)GH; (void)nvars; (void)var_index; (void)narrays; (void)temp_diff;
  return 0;
#endif
}
