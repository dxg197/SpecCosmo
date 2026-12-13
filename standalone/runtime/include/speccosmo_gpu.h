/* SpecCosmo standalone: running SC_LOOP3 loops of the physics code on an NVIDIA GPU (CUDA only).
 *
 * Included through SpecGRMHD/src/sc_parfor.h when the physics files are compiled with nvcc (see
 * gpu_physics.cu.in). When the GPU is in use (CCTKi_gpu_physics), grid functions, the cGH and the
 * physics code's own malloc'ed arrays live in CUDA managed memory, so the loop bodies can use the
 * same pointers on the GPU; each SC_LOOP3 becomes one kernel with one thread per point, and the
 * program waits for it to finish before going on, so the CPU code around the loops sees the
 * results as before. Without a GPU the same loops run on the CPU in their original order. */
#ifndef SPECCOSMO_GPU_H
#define SPECCOSMO_GPU_H

#include <cuda_runtime.h>
#include <stddef.h>
#include <stdio.h>

#include "cctk.h"
#include "cctki_runtime.h" /* CCTKi_gpu_physics, CCTKi_GpuMalloc/Free, CCTKi_GpuLoopFailed */

#define SC_HD __host__ __device__

/* malloc/free in the physics files: managed memory when the GPU is in use, so that pointer
 * tables like bssn_g[m][n][p][q] can be followed on the GPU as well */
struct sc_anyptr {
  void *p;
  template <class T> operator T *() const { return (T *)p; }
};
static inline sc_anyptr sc_malloc_any(size_t n) { return sc_anyptr{CCTKi_GpuMalloc(n)}; }
#define malloc(n) sc_malloc_any(n)
#define free(p) CCTKi_GpuFree(p)

/* warnings from inside a loop: printed by the GPU thread (level 0 stops the kernel) */
static inline SC_HD int sc_warn(int level, int line, const char *file, const char *thorn, const char *msg) {
#ifdef __CUDA_ARCH__
  printf("WARNING[%d] (%s, GPU) %s:%d: %s\n", level, thorn, file, line, msg);
  if (level == 0) __trap();
  return 0;
#else
  return CCTK_Warn(level, line, file, thorn, msg);
#endif
}
#undef CCTK_WARN
#define CCTK_WARN(l, m) sc_warn((l), __LINE__, __FILE__, CCTK_THORNSTRING, (m))

template <class F>
__global__ void __launch_bounds__(128) sc_loop3_kernel(F f, int k0, int nk, int j0, int nj, int i0, int ni) {
  const long long n = (long long)nk * nj * ni;
  F g = f; /* this thread's copies of the function's local variables */
  for (long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x; t < n; t += (long long)blockDim.x * gridDim.x) {
    const int i = i0 + (int)(t % ni);
    const long long r = t / ni;
    g(k0 + (int)(r / nj), j0 + (int)(r % nj), i);
  }
}

template <class F>
static void sc_loop3(const char *file, int line, int k0, int k1, int j0, int j1, int i0, int i1, F f) {
  if (k1 <= k0 || j1 <= j0 || i1 <= i0) return;
  if (!CCTKi_gpu_loops || !CCTKi_GpuLoopSelected(file, line)) { /* CPU: the original loop order, local variables shared as before */
    F g = f;
    for (int k = k0; k < k1; k++)
      for (int j = j0; j < j1; j++)
        for (int i = i0; i < i1; i++) g(k, j, i);
    return;
  }
  const long long n = (long long)(k1 - k0) * (j1 - j0) * (i1 - i0);
  const int threads = 128;
  long long blocks = (n + threads - 1) / threads;
  if (blocks > 1048576) blocks = 1048576;
  sc_loop3_kernel<<<(unsigned)blocks, threads>>>(f, k0, k1 - k0, j0, j1 - j0, i0, i1 - i0);
  cudaError_t e = cudaGetLastError();
  if (e == cudaSuccess) e = cudaDeviceSynchronize();
  if (e != cudaSuccess) CCTKi_GpuLoopFailed(file, line, cudaGetErrorString(e));
}

/* the loop variables become the lambda's parameters; everything else is captured by value */
#define SC_LOOP3(k, k0, k1, j, j0, j1, i, i0, i1)                                                     \
  sc_loop3(__FILE__, __LINE__, (int)(k0), (int)(k1), (int)(j0), (int)(j1), (int)(i0), (int)(i1),      \
           [=] __host__ __device__(int k, int j, int i) mutable
#define SC_LOOP3_END );

#endif
