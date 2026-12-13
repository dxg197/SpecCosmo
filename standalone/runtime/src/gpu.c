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

void *CCTKi_DataAlloc(size_t bytes) {
  void *p = NULL;
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) {
    p = scgpu_managed_alloc(bytes);
    if (!p) CCTKi_Fatal("out of GPU memory (%zu bytes more)", bytes);
    return p;
  }
#endif
  if (posix_memalign(&p, 64, bytes ? bytes : 1) != 0 || !p) return NULL;
  return p;
}

void CCTKi_DataFree(void *p) {
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics) { scgpu_managed_free(p); return; }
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
