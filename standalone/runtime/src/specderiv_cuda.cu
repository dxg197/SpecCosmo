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

/* ------------------------------------------------------------------ reductions (reduce.c)
 * CarpetReduce semantics over the box lo..hi of a grid function: min, max, weighted sum, sum of
 * |v|, sum of v^2, max |v|, product, weighted count, NaN flag. A fixed launch shape and a fixed
 * order of combining make the result reproducible from run to run; sums differ from the CPU's
 * sequential order at round-off. */
struct red_acc {
  double min, max, sum, sumabs, sumsq, maxabs, prod, count;
  int nan;
};
__device__ static void red_init(red_acc &a) {
  a.min = HUGE_VAL; a.max = -HUGE_VAL; a.sum = a.sumabs = a.sumsq = a.maxabs = 0; a.prod = 1; a.count = 0; a.nan = 0;
}
__device__ static void red_merge(red_acc &a, const red_acc &b) {
  a.min = fmin(a.min, b.min); a.max = fmax(a.max, b.max);
  a.sum += b.sum; a.sumabs += b.sumabs; a.sumsq += b.sumsq; a.maxabs = fmax(a.maxabs, b.maxabs);
  a.prod *= b.prod; a.count += b.count; a.nan |= b.nan;
}
#define RED_BLOCKS 512
#define RED_THREADS 256
__global__ static void __launch_bounds__(RED_THREADS)
reduce_kernel(const double *d, int i0, int ni, int j0, int nj, int k0, int nk, int ax, int ay,
              int lb0, int lb1, int lb2, int g0, int g1, int g2, int weighted, red_acc *out) {
  __shared__ red_acc sh[RED_THREADS];
  red_acc a;
  red_init(a);
  const long long n = (long long)ni * nj * nk;
  for (long long q = blockIdx.x * (long long)blockDim.x + threadIdx.x; q < n; q += (long long)gridDim.x * blockDim.x) {
    int i = i0 + (int)(q % ni), j = j0 + (int)((q / ni) % nj), k = k0 + (int)(q / ((long long)ni * nj));
    double v = d[i + (size_t)ax * (j + (size_t)ay * k)];
    double w = 1.0;
    if (weighted) {
      int p0 = i + lb0, p1 = j + lb1, p2 = k + lb2;
      if (g0 > 1 && (p0 == 0 || p0 == g0 - 1)) w *= 0.5;
      if (g1 > 1 && (p1 == 0 || p1 == g1 - 1)) w *= 0.5;
      if (g2 > 1 && (p2 == 0 || p2 == g2 - 1)) w *= 0.5;
    }
    if (v != v) a.nan = 1;
    a.min = fmin(a.min, v); a.max = fmax(a.max, v);
    a.sum += w * v; a.sumabs += w * fabs(v); a.sumsq += w * v * v; a.maxabs = fmax(a.maxabs, fabs(v));
    a.prod *= v; a.count += w;
  }
  sh[threadIdx.x] = a;
  __syncthreads();
  for (int s = RED_THREADS / 2; s > 0; s >>= 1) {
    if ((int)threadIdx.x < s) red_merge(sh[threadIdx.x], sh[threadIdx.x + s]);
    __syncthreads();
  }
  if (threadIdx.x == 0) out[blockIdx.x] = sh[0];
}
extern "C" int scgpu_reduce(const double *data, const int lo[3], const int hi[3], const int ash[3], const int lbnd[3],
                            const int gsh[3], int weighted, double res[9]) {
  static red_acc *d_out;
  static red_acc h_out[RED_BLOCKS];
  if (!d_out && cudaMalloc(&d_out, sizeof(red_acc) * RED_BLOCKS) != cudaSuccess) return 0;
  int ni = hi[0] - lo[0], nj = hi[1] - lo[1], nk = hi[2] - lo[2];
  if (ni <= 0 || nj <= 0 || nk <= 0) return 0;
  reduce_kernel<<<RED_BLOCKS, RED_THREADS>>>(data, lo[0], ni, lo[1], nj, lo[2], nk, ash[0], ash[1], lbnd[0], lbnd[1],
                                              lbnd[2], gsh[0], gsh[1], gsh[2], weighted, d_out);
  CK(cudaGetLastError());
  CK(cudaMemcpy(h_out, d_out, sizeof(red_acc) * RED_BLOCKS, cudaMemcpyDeviceToHost));
  red_acc a = h_out[0];
  for (int b = 1; b < RED_BLOCKS; b++) { /* the same merge, in block order, on the host */
    const red_acc &c = h_out[b];
    a.min = fmin(a.min, c.min); a.max = fmax(a.max, c.max);
    a.sum += c.sum; a.sumabs += c.sumabs; a.sumsq += c.sumsq; a.maxabs = fmax(a.maxabs, c.maxabs);
    a.prod *= c.prod; a.count += c.count; a.nan |= c.nan;
  }
  res[0] = a.min; res[1] = a.max; res[2] = a.sum; res[3] = a.sumabs; res[4] = a.sumsq; res[5] = a.maxabs;
  res[6] = a.prod; res[7] = a.count; res[8] = a.nan;
  return 1;
}

/* ------------------------------------------------------------- MoL_RK_Adapt (MoL/src/Adams.c)
 * temp_diff = |Error|/(|Old|+|Update|) on the interior, 1 where that is not below 1 or is NaN (as Adams.c) */
__global__ static void rk_adapt_kernel(const double *old, const double *upd, const double *err, double *td, int i0,
                                       int ni, int j0, int nj, int k0, int nk, int ax, int ay) {
  const long long n = (long long)ni * nj * nk;
  for (long long q = blockIdx.x * (long long)blockDim.x + threadIdx.x; q < n; q += (long long)gridDim.x * blockDim.x) {
    int i = i0 + (int)(q % ni), j = j0 + (int)((q / ni) % nj), k = k0 + (int)(q / ((long long)ni * nj));
    size_t x = i + (size_t)ax * (j + (size_t)ay * k);
    double total = fabs(old[x]) + fabs(upd[x]);
    td[x] = err[x] == 0.0 ? 0.0 : (total != 0.0 && fabs(err[x]) < total) ? fabs(err[x]) / total : 1.0;
  }
}
extern "C" int scgpu_rk_adapt(const double *old, const double *upd, const double *err, double *temp_diff,
                              const int lo[3], const int hi[3], const int ash[3]) {
  int ni = hi[0] - lo[0], nj = hi[1] - lo[1], nk = hi[2] - lo[2];
  if (ni <= 0 || nj <= 0 || nk <= 0) return 1;
  long long n = (long long)ni * nj * nk, b = (n + 255) / 256;
  rk_adapt_kernel<<<(int)(b > 65535 ? 65535 : b), 256>>>(old, upd, err, temp_diff, lo[0], ni, lo[1], nj, lo[2], nk,
                                                         ash[0], ash[1]);
  CK(cudaGetLastError());
  CK(cudaDeviceSynchronize());
  return 1;
}

/* ------------------------------------------------- bulk moves of managed memory (main.c)
 * Routines that stay on the CPU (MHD_Analysis, output) read many grid functions. Moving all grid
 * data in one prefetch each way is much faster than migrating it page by page on demand. */
extern "C" void scgpu_prefetch(void *p, size_t bytes, int to_device) {
  if (!p || !bytes) return;
  int dev = 0;
  cudaGetDevice(&dev);
#if CUDART_VERSION >= 13000
  cudaMemLocation loc;
  loc.type = to_device ? cudaMemLocationTypeDevice : cudaMemLocationTypeHost;
  loc.id = to_device ? dev : 0;
  cudaMemPrefetchAsync(p, bytes, loc, 0, 0);
#else
  cudaMemPrefetchAsync(p, bytes, to_device ? dev : cudaCpuDeviceId, 0);
#endif
}
extern "C" void scgpu_prefetch_wait(void) { cudaDeviceSynchronize(); }
