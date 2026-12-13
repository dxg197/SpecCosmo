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

/* ------------------------------------------------------------ physics on the GPU (one process) */
/* Grid functions and the physics code's arrays are in managed memory; derivatives never leave the
 * GPU: the interior of the input is packed, transformed, and every requested derivative is written
 * into its output array, interior from the transform, ghost points 0 (as SpecDeriv_Write_*). */
__global__ static void pack(const double *in, double *out, int nx, int ny, int nz, int ax, int ay, int g0,
                            int g1, int g2) {
  size_t N = (size_t)nx * ny * nz;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < N; q += (size_t)gridDim.x * blockDim.x) {
    int i = (int)(q % nx), j = (int)((q / nx) % ny), k = (int)(q / ((size_t)nx * ny));
    out[q] = in[(size_t)(i + g0) + (size_t)ax * ((size_t)(j + g1) + (size_t)ay * (k + g2))];
  }
}

__global__ static void scatter(const double *r, double *out, int lx, int ly, int lz, int ax, int ay, int g0,
                               int g1, int g2, double norm) {
  size_t M = (size_t)lx * ly * lz;
  int nx = lx - 2 * g0, ny = ly - 2 * g1;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < M; q += (size_t)gridDim.x * blockDim.x) {
    int i = (int)(q % lx), j = (int)((q / lx) % ly), k = (int)(q / ((size_t)lx * ly));
    int in = i >= g0 && i < lx - g0 && j >= g1 && j < ly - g1 && k >= g2 && k < lz - g2;
    out[(size_t)i + (size_t)ax * ((size_t)j + (size_t)ay * k)] =
        in ? r[(size_t)(i - g0) + (size_t)nx * ((size_t)(j - g1) + (size_t)ny * (k - g2))] / norm : 0.0;
  }
}

extern "C" int scgpu_direct(const int lsh[3], const int ash[3], const int ng[3], const double L[3], int dealias,
                            const double *in, int nd, const int *a, const int *b, int nout, const int *which,
                            double *const *out) {
  static double *d_res[9];
  static size_t res_n;
  int nx = lsh[0] - 2 * ng[0], ny = lsh[1] - 2 * ng[1], nz = lsh[2] - 2 * ng[2];
  if (!setup(nx, ny, nz)) return 0;
  size_t N = (size_t)nx * ny * nz, H = (size_t)(nx / 2 + 1) * ny * nz, M = (size_t)lsh[0] * lsh[1] * lsh[2];
  if (res_n != N) {
    for (int d = 0; d < 9; d++) { cudaFree(d_res[d]); d_res[d] = NULL; }
    for (int d = 0; d < 9; d++) CK(cudaMalloc(&d_res[d], N * sizeof(double)));
    res_n = N;
  }
  const double norm = (double)((long long)nx * ny * nz);
  const int threads = 256;
  auto blocks = [&](size_t n) { size_t b = (n + threads - 1) / threads; return (int)(b > 65535 ? 65535 : b); };
  pack<<<blocks(N), threads>>>(in, d_in, nx, ny, nz, ash[0], ash[1], ng[0], ng[1], ng[2]);
  CK(cudaGetLastError());
  CF(cufftExecD2Z(pf, d_in, d_hat));
  for (int o = 0; o < nd; o++) {
    multiply<<<blocks(H), threads>>>(d_hat, d_tmp, nx, ny, nz, L[0], L[1], L[2], a[o], b[o], dealias);
    CK(cudaGetLastError());
    CF(cufftExecZ2D(pb, d_tmp, d_res[o]));
  }
  for (int o = 0; o < nout; o++) {
    scatter<<<blocks(M), threads>>>(d_res[which[o]], out[o], lsh[0], lsh[1], lsh[2], ash[0], ash[1], ng[0], ng[1],
                                    ng[2], norm);
    CK(cudaGetLastError());
  }
  CK(cudaDeviceSynchronize());
  return 1;
}

/* managed memory for grid functions (kept for the whole run) */
extern "C" void *scgpu_managed_alloc(size_t bytes) {
  void *p = NULL;
  if (cudaMallocManaged(&p, bytes ? bytes : 1, cudaMemAttachGlobal) != cudaSuccess) return NULL;
  return p;
}
extern "C" void scgpu_managed_free(void *p) { if (p) cudaFree(p); }

/* the physics code mallocs and frees its temporary arrays on every call: keep freed blocks by size
 * (cudaMallocManaged/cudaFree are slow and synchronize). A 256-byte header holds the size. */
#include <map>
#include <vector>
static std::map<size_t, std::vector<char *>> pool;
extern "C" void *scgpu_pool_alloc(size_t bytes) {
  const size_t hdr = 256;
  auto &v = pool[bytes];
  char *p;
  if (!v.empty()) {
    p = v.back();
    v.pop_back();
  } else {
    if (cudaMallocManaged((void **)&p, bytes + hdr, cudaMemAttachGlobal) != cudaSuccess) return NULL;
    *(size_t *)p = bytes;
  }
  return p + hdr;
}
extern "C" void scgpu_pool_free(void *q) {
  if (!q) return;
  char *p = (char *)q - 256;
  pool[*(size_t *)p].push_back(p);
}

extern "C" const char *scgpu_last_error(void) { return cudaGetErrorString(cudaGetLastError()); }

/* MoL's linear combinations, same order of operations: v = scale*v + f0*s0 + f1*s1 + ... */
struct lc_args {
  const double *src[16];
  double fact[16];
};
__global__ static void lincomb(double *v, double scale, lc_args a, int n, size_t N) {
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < N; q += (size_t)gridDim.x * blockDim.x) {
    double t = scale == 0.0 ? 0.0 : scale * v[q];
    for (int s = 0; s < n; s++) t += a.fact[s] * a.src[s][q];
    v[q] = t;
  }
}
extern "C" int scgpu_lincomb(double *v, double scale, const double *const *src, const double *fact, int n, size_t N) {
  if (n > 16) return 0;
  lc_args a;
  for (int s = 0; s < n; s++) { a.src[s] = src[s]; a.fact[s] = fact[s]; }
  size_t b = (N + 255) / 256;
  lincomb<<<(int)(b > 65535 ? 65535 : b), 256>>>(v, scale, a, n, N);
  CK(cudaGetLastError());
  CK(cudaDeviceSynchronize());
  return 1;
}

/* periodic ghost zones with one process (grid.c): x, then y (rows including the x ghosts), then
 * whole z planes; every value copied comes from interior points of the same direction */
__global__ static void wrap_x(double *const *vars, int nv, int nx, int ny, int nz, int ng) {
  int N = nx - 2 * ng;
  size_t M = (size_t)nv * ny * nz * ng;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < M; q += (size_t)gridDim.x * blockDim.x) {
    int i = (int)(q % ng);
    size_t r = q / ng;
    size_t row = r % ((size_t)ny * nz);
    double *p = vars[r / ((size_t)ny * nz)] + (size_t)nx * row;
    p[i] = p[i + N];
    p[nx - 1 - i] = p[nx - 1 - i - N];
  }
}
__global__ static void wrap_y(double *const *vars, int nv, int nx, int ny, int nz, int ng) {
  int N = ny - 2 * ng;
  size_t M = (size_t)nv * nz * ng * nx;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < M; q += (size_t)gridDim.x * blockDim.x) {
    int i = (int)(q % nx);
    size_t r = q / nx;
    int j = (int)(r % ng);
    r /= ng;
    int k = (int)(r % nz);
    double *p = vars[r / nz] + (size_t)nx * ny * k;
    p[(size_t)nx * j + i] = p[(size_t)nx * (j + N) + i];
    p[(size_t)nx * (ny - 1 - j) + i] = p[(size_t)nx * (ny - 1 - j - N) + i];
  }
}
__global__ static void copy_planes(double *const *vars, int nv, size_t plane, const int *dst, const int *src, int np) {
  size_t M = (size_t)nv * np * plane;
  for (size_t q = blockIdx.x * (size_t)blockDim.x + threadIdx.x; q < M; q += (size_t)gridDim.x * blockDim.x) {
    size_t e = q % plane, r = q / plane;
    int t = (int)(r % np);
    double *p = vars[r / np];
    p[plane * dst[t] + e] = p[plane * src[t] + e];
  }
}
extern "C" int scgpu_sync(double *const *vars, int nv, int nx, int ny, int nz, int px, int ngx, int py, int ngy,
                          const int *dst, const int *src, int np) {
  static double **d_vars;
  static int cap;
  static int *d_planes;
  static int pcap;
  if (nv > cap) {
    cudaFree(d_vars);
    CK(cudaMalloc(&d_vars, sizeof(double *) * nv));
    cap = nv;
  }
  if (2 * np > pcap) {
    cudaFree(d_planes);
    CK(cudaMalloc(&d_planes, sizeof(int) * 2 * (np ? np : 1)));
    pcap = 2 * np;
  }
  CK(cudaMemcpy(d_vars, vars, sizeof(double *) * nv, cudaMemcpyHostToDevice));
  auto blocks = [](size_t n) { size_t b = (n + 255) / 256; return (int)(b > 65535 ? 65535 : (b ? b : 1)); };
  if (px && ngx) wrap_x<<<blocks((size_t)nv * ny * nz * ngx), 256>>>(d_vars, nv, nx, ny, nz, ngx);
  if (py && ngy) wrap_y<<<blocks((size_t)nv * nz * ngy * nx), 256>>>(d_vars, nv, nx, ny, nz, ngy);
  if (np) {
    CK(cudaMemcpy(d_planes, dst, sizeof(int) * np, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_planes + np, src, sizeof(int) * np, cudaMemcpyHostToDevice));
    size_t plane = (size_t)nx * ny;
    copy_planes<<<blocks((size_t)nv * np * plane), 256>>>(d_vars, nv, plane, d_planes, d_planes + np, np);
  }
  CK(cudaGetLastError());
  CK(cudaDeviceSynchronize());
  return 1;
}
