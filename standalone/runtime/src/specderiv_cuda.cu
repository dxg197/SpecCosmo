/* SpecCosmo standalone runtime: spectral derivatives with cuFFT (see specderiv.c).
 *
 * One forward D2Z transform per input field; for each requested derivative a kernel multiplies
 * the half spectrum by i k_a or -k_a k_b (k = 0 at the Nyquist frequency, |k| > N/3 dropped if
 * dealias) and a Z2D transform brings it back; a second kernel divides by N. Plans and device
 * buffers are kept between calls and rebuilt when the grid size changes. Host arrays are the
 * grid functions themselves (pageable), copied once in and once out per derivative. */
#include <cuda_runtime.h>
#include <cufft.h>
#include <stdio.h>
#include <string.h>

#include "speccosmo_specderiv.h"

#define CK(x)                                                                                    \
  do {                                                                                           \
    cudaError_t e_ = (x);                                                                        \
    if (e_ != cudaSuccess) {                                                                     \
      fprintf(stderr, "SpecCosmo GPU: %s failed: %s\n", #x, cudaGetErrorString(e_));             \
      return 0;                                                                                  \
    }                                                                                            \
  } while (0)
#define CF(x)                                                                                    \
  do {                                                                                           \
    cufftResult r_ = (x);                                                                        \
    if (r_ != CUFFT_SUCCESS) {                                                                   \
      fprintf(stderr, "SpecCosmo GPU: %s failed: cuFFT error %d\n", #x, (int)r_);                \
      return 0;                                                                                  \
    }                                                                                            \
  } while (0)

static int dims[3];
static cufftHandle pf, pb;
static double *d_in, *d_out;
static cufftDoubleComplex *d_hat, *d_tmp;

extern "C" int scgpu_init(char *name, int namelen) {
  int n = 0;
  if (cudaGetDeviceCount(&n) != cudaSuccess || n < 1) return 0;
  int dev = 0;
  /* with several GPUs and a scheduler, CUDA_VISIBLE_DEVICES already picks ours; use the first */
  if (cudaSetDevice(dev) != cudaSuccess) return 0;
  cudaDeviceProp p;
  if (cudaGetDeviceProperties(&p, dev) != cudaSuccess) return 0;
  snprintf(name, (size_t)namelen, "%s, %.0f GB, compute capability %d.%d", p.name,
           p.totalGlobalMem / 1073741824.0, p.major, p.minor);
  return 1;
}

extern "C" double *scgpu_host_alloc(size_t bytes) {
  void *p = NULL;
  if (cudaMallocHost(&p, bytes) != cudaSuccess) return NULL;
  return (double *)p;
}
extern "C" void scgpu_host_free(double *p) { cudaFreeHost(p); }

static int setup(int nx, int ny, int nz) {
  if (dims[0] == nx && dims[1] == ny && dims[2] == nz) return 1;
  if (dims[0]) {
    cufftDestroy(pf); cufftDestroy(pb);
    cudaFree(d_in); cudaFree(d_out); cudaFree(d_hat); cudaFree(d_tmp);
    dims[0] = 0;
  }
  size_t N = (size_t)nx * ny * nz, H = (size_t)(nx / 2 + 1) * ny * nz;
  CK(cudaMalloc(&d_in, N * sizeof(double)));
  CK(cudaMalloc(&d_out, N * sizeof(double)));
  CK(cudaMalloc(&d_hat, H * sizeof(cufftDoubleComplex)));
  CK(cudaMalloc(&d_tmp, H * sizeof(cufftDoubleComplex)));
  CF(cufftPlan3d(&pf, nz, ny, nx, CUFFT_D2Z)); /* row-major, x fastest: dimensions (nz, ny, nx) */
  CF(cufftPlan3d(&pb, nz, ny, nx, CUFFT_Z2D));
  dims[0] = nx; dims[1] = ny; dims[2] = nz;
  return 1;
}

__device__ static double kval(int i, int n, double L) {
  const double K = 8.0 * atan(1.0);
  if (2 * i < n) return (double)i * K / L;
  if (2 * i > n) return (double)(i - n) * K / L;
  return 0.0;
}
__device__ static int band(int i, int n) { return 3 * i > n && 3 * i < 2 * n; }

__global__ static void multiply(const cufftDoubleComplex *hat, cufftDoubleComplex *tmp, int nx, int ny,
                                int nz, double Lx, double Ly, double Lz, int a, int b, int dealias) {
  int nh = nx / 2 + 1;
  size_t H = (size_t)nh * ny * nz;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < H; q += (size_t)gridDim.x * blockDim.x) {
    int idx[3], n[3] = {nx, ny, nz};
    double L[3] = {Lx, Ly, Lz};
    idx[0] = (int)(q % nh);
    idx[1] = (int)((q / nh) % ny);
    idx[2] = (int)(q / ((size_t)nh * ny));
    double re = hat[q].x, im = hat[q].y, ka = kval(idx[a], n[a], L[a]);
    cufftDoubleComplex r;
    if (dealias && (band(idx[a], n[a]) || (b >= 0 && band(idx[b], n[b])))) {
      r.x = 0.0; r.y = 0.0;
    } else if (b < 0) {
      r.x = -ka * im; r.y = ka * re;
    } else {
      double f = -1.0 * ka * kval(idx[b], n[b], L[b]);
      r.x = f * re; r.y = f * im;
    }
    tmp[q] = r;
  }
}

__global__ static void scale(double *x, size_t N, double norm) {
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < N; q += (size_t)gridDim.x * blockDim.x)
    x[q] = x[q] / norm;
}

extern "C" int scgpu_derivs(int nx, int ny, int nz, const double L[3], int dealias, const double *in,
                            int nout, const int *a, const int *b, double *const *out) {
  if (!setup(nx, ny, nz)) return 0;
  size_t N = (size_t)nx * ny * nz, H = (size_t)(nx / 2 + 1) * ny * nz;
  const double norm = (double)((long long)nx * ny * nz);
  int threads = 256;
  int blocksH = (int)((H + threads - 1) / threads), blocksN = (int)((N + threads - 1) / threads);
  if (blocksH > 65535) blocksH = 65535;
  if (blocksN > 65535) blocksN = 65535;
  CK(cudaMemcpy(d_in, in, N * sizeof(double), cudaMemcpyHostToDevice));
  CF(cufftExecD2Z(pf, d_in, d_hat));
  for (int o = 0; o < nout; o++) {
    multiply<<<blocksH, threads>>>(d_hat, d_tmp, nx, ny, nz, L[0], L[1], L[2], a[o], b[o], dealias);
    CK(cudaGetLastError());
    CF(cufftExecZ2D(pb, d_tmp, d_out)); /* overwrites d_tmp, which is refilled each time */
    scale<<<blocksN, threads>>>(d_out, N, norm);
    CK(cudaGetLastError());
    CK(cudaMemcpy(out[o], d_out, N * sizeof(double), cudaMemcpyDeviceToHost));
  }
  return 1;
}
