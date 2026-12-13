/* SpecCosmo standalone runtime: global reductions (CarpetReduce semantics). */
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>

#include "cctki_runtime.h"

static const struct { const char *name; int h; } rednames[] = {
    {"minimum", CCTKI_RED_MIN}, {"min", CCTKI_RED_MIN}, {"maximum", CCTKI_RED_MAX}, {"max", CCTKI_RED_MAX},
    {"sum", CCTKI_RED_SUM}, {"average", CCTKI_RED_AVG}, {"mean", CCTKI_RED_AVG}, {"norm1", CCTKI_RED_NORM1},
    {"L1Norm", CCTKI_RED_NORM1}, {"norm2", CCTKI_RED_NORM2}, {"L2Norm", CCTKI_RED_NORM2},
    {"norm_inf", CCTKI_RED_NORMINF}, {"norminf", CCTKI_RED_NORMINF}, {"count", CCTKI_RED_COUNT},
    {"sum_abs", CCTKI_RED_SUMABS}, {"sum_squared", CCTKI_RED_SUMSQ}, {"product", CCTKI_RED_PRODUCT}, {NULL, 0}};

int CCTK_ReductionHandle(const char *name) {
  for (int i = 0; rednames[i].name; i++)
    if (CCTK_Equals(rednames[i].name, name)) return rednames[i].h;
  CCTK_VWarn(1, __LINE__, __FILE__, "Runtime", "unknown reduction operator '%s'", name);
  return -1;
}
int CCTK_ReductionArrayHandle(const char *name) { return CCTK_ReductionHandle(name); }
int CCTK_LocalArrayReductionHandle(const char *name) { return CCTK_ReductionHandle(name); }

const char *CCTKi_ReductionName(int h) {
  for (int i = 0; rednames[i].name; i++)
    if (rednames[i].h == h) return rednames[i].name;
  return "?";
}

typedef struct { double min, max, sum, sumabs, sumsq, maxabs, prod, count; } acc_t;

static void acc_init(acc_t *a) {
  a->min = HUGE_VAL; a->max = -HUGE_VAL; a->sum = a->sumabs = a->sumsq = 0; a->maxabs = 0; a->prod = 1; a->count = 0;
}

/* w is the CarpetReduce weight of the point: 1 in general, 1/2 per direction on
 * the outermost layer of grid points (trapezoidal rule). min/max ignore it. */
static void acc_addw(acc_t *a, double v, double w) {
  if (v < a->min) a->min = v;
  if (v > a->max) a->max = v;
  if (isnan(v)) { a->min = a->max = v; }
  a->sum += w * v; a->sumabs += w * fabs(v); a->sumsq += w * v * v; a->prod *= v;
  if (fabs(v) > a->maxabs || isnan(v)) a->maxabs = fabs(v);
  a->count += w;
}
static void acc_add(acc_t *a, double v) { acc_addw(a, v, 1.0); }

/* weight of local point (i,j,k) of a grid function */
static double point_weight(const cGH *GH, int i, int j, int k) {
  if (!CCTKi_grid.reduce_include_boundary) return 1.0;
  int p[3] = {i + GH->cctk_lbnd[0], j + GH->cctk_lbnd[1], k + GH->cctk_lbnd[2]};
  double w = 1.0;
  for (int d = 0; d < 3; d++)
    if (GH->cctk_gsh[d] > 1 && (p[d] == 0 || p[d] == GH->cctk_gsh[d] - 1)) w *= 0.5;
  return w;
}

static double acc_result(const acc_t *a, int h) {
  switch (h) {
    case CCTKI_RED_MIN: return a->min;
    case CCTKI_RED_MAX: return a->max;
    case CCTKI_RED_SUM: return a->sum;
    case CCTKI_RED_AVG: return a->count > 0 ? a->sum / a->count : 0.0;
    case CCTKI_RED_NORM1: return a->count > 0 ? a->sumabs / a->count : 0.0;
    case CCTKI_RED_NORM2: return a->count > 0 ? sqrt(a->sumsq / a->count) : 0.0;
    case CCTKI_RED_NORMINF: return a->maxabs;
    case CCTKI_RED_COUNT: return a->count;
    case CCTKI_RED_SUMABS: return a->sumabs;
    case CCTKI_RED_SUMSQ: return a->sumsq;
    case CCTKI_RED_PRODUCT: return a->prod;
  }
  return 0.0;
}

static void acc_allreduce(acc_t *a) {
  double mx[3] = {-a->min, a->max, a->maxabs};
  double sm[4] = {a->sum, a->sumabs, a->sumsq, a->count};
  double gmx[3], gsm[4], gprod;
  int nanflag = isnan(a->min) || isnan(a->max), gnan;
  MPI_Allreduce(mx, gmx, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(sm, gsm, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&a->prod, &gprod, 1, MPI_DOUBLE, MPI_PROD, MPI_COMM_WORLD);
  MPI_Allreduce(&nanflag, &gnan, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  a->min = -gmx[0]; a->max = gmx[1]; a->maxabs = gmx[2];
  a->sum = gsm[0]; a->sumabs = gsm[1]; a->sumsq = gsm[2]; a->count = gsm[3]; a->prod = gprod;
  if (gnan) a->min = a->max = a->maxabs = NAN;
}

/* with the physics on the GPU, a real grid function is reduced there (gpu.c) */
static int gpu_reduce(const cGH *GH, const void *data, const int lo[3], const int hi[3], acc_t *a) {
  double r[9];
  if (!CCTKi_GpuReduce(GH, (const double *)data, lo, hi, CCTKi_grid.reduce_include_boundary, r)) return 0;
  a->min = r[0]; a->max = r[1]; a->sum = r[2]; a->sumabs = r[3]; a->sumsq = r[4]; a->maxabs = r[5];
  a->prod = r[6]; a->count = r[7];
  if (r[8] != 0) a->min = a->max = a->maxabs = NAN;
  return 1;
}

int CCTKi_ReduceVar(const cGH *GH, int h, int vi, int tl, double *result) {
  int gi = CCTK_GroupIndexFromVarI(vi);
  if (gi < 0) return -1;
  cctki_group *G = &CCTKi_groups[gi];
  void *data = CCTKi_VarPtr(vi, tl);
  acc_t a;
  acc_init(&a);
  if (!data) {
    *result = 0.0;
    return -2;
  }
  int isint = G->vartype == CCTK_VARIABLE_INT;
  if (G->gtype == CCTK_GF) {
    int lo[3], hi[3];
    CCTKi_ReductionRange(GH, lo, hi);
    if (!isint && gpu_reduce(GH, data, lo, hi, &a)) {
      acc_allreduce(&a);
    } else
    for (int k = lo[2]; k < hi[2]; k++)
      for (int j = lo[1]; j < hi[1]; j++)
        for (int i = lo[0]; i < hi[0]; i++) {
          size_t idx = (size_t)CCTK_GFINDEX3D(GH, i, j, k);
          acc_addw(&a, isint ? (double)((CCTK_INT *)data)[idx] : ((CCTK_REAL *)data)[idx], point_weight(GH, i, j, k));
        }
    acc_allreduce(&a);
  } else {
    /* grid scalars and DISTRIB=CONSTANT arrays are replicated: reduce locally */
    size_t n = G->gtype == CCTK_SCALAR ? 1 : (size_t)G->size[0] * G->size[1] * G->size[2];
    for (size_t i = 0; i < n; i++) acc_add(&a, isint ? (double)((CCTK_INT *)data)[i] : ((CCTK_REAL *)data)[i]);
  }
  *result = acc_result(&a, h);
  return 0;
}

/* several reductions of one variable with a single pass and one MPI call */
int CCTKi_ReduceVarMulti(const cGH *GH, int vi, int nh, const int *handles, double *results) {
  int gi = CCTK_GroupIndexFromVarI(vi);
  if (gi < 0) return -1;
  cctki_group *G = &CCTKi_groups[gi];
  void *data = CCTKi_VarPtr(vi, 0);
  acc_t a;
  acc_init(&a);
  if (!data) { for (int i = 0; i < nh; i++) results[i] = 0; return -2; }
  int isint = G->vartype == CCTK_VARIABLE_INT;
  if (G->gtype == CCTK_GF) {
    int lo[3], hi[3];
    CCTKi_ReductionRange(GH, lo, hi);
    if (!isint && gpu_reduce(GH, data, lo, hi, &a)) {
      acc_allreduce(&a);
    } else
    for (int k = lo[2]; k < hi[2]; k++)
      for (int j = lo[1]; j < hi[1]; j++)
        for (int i = lo[0]; i < hi[0]; i++) {
          size_t idx = (size_t)CCTK_GFINDEX3D(GH, i, j, k);
          acc_addw(&a, isint ? (double)((CCTK_INT *)data)[idx] : ((CCTK_REAL *)data)[idx], point_weight(GH, i, j, k));
        }
    acc_allreduce(&a);
  } else {
    size_t n = G->gtype == CCTK_SCALAR ? 1 : (size_t)G->size[0] * G->size[1] * G->size[2];
    for (size_t i = 0; i < n; i++) acc_add(&a, isint ? (double)((CCTK_INT *)data)[i] : ((CCTK_REAL *)data)[i]);
  }
  for (int i = 0; i < nh; i++) results[i] = acc_result(&a, handles[i]);
  return 0;
}

int CCTK_Reduce(const cGH *GH, int proc, int handle, int num_out, int outtype, void *outvals, int num_in, ...) {
  (void)proc;
  if (handle < 0) return -1;
  va_list ap;
  va_start(ap, num_in);
  int ierr = 0;
  for (int n = 0; n < num_in; n++) {
    int vi = va_arg(ap, int);
    double r = 0.0;
    if (CCTKi_ReduceVar(GH, handle, vi, 0, &r) < 0) ierr = -1;
    if (n < num_out || num_out == num_in) {
      if (outtype == CCTK_VARIABLE_INT) ((CCTK_INT *)outvals)[n] = (CCTK_INT)r;
      else ((CCTK_REAL *)outvals)[n] = r;
    }
  }
  va_end(ap);
  return ierr;
}

int CCTK_ReduceLocalScalar(const cGH *GH, int proc, int handle, const void *in, void *out, int type) {
  (void)GH; (void)proc;
  acc_t a;
  acc_init(&a);
  acc_add(&a, type == CCTK_VARIABLE_INT ? (double)*(const CCTK_INT *)in : *(const CCTK_REAL *)in);
  acc_allreduce(&a);
  double r = acc_result(&a, handle);
  if (type == CCTK_VARIABLE_INT) *(CCTK_INT *)out = (CCTK_INT)r;
  else *(CCTK_REAL *)out = r;
  return 0;
}

/* element-wise global reduction of local arrays (MoL adaptive step size) */
int CCTK_ReduceLocArrayToArray1D(const cGH *GH, int proc, int handle, const void *in, void *out, int n, int type) {
  (void)GH; (void)proc;
  MPI_Datatype dt = type == CCTK_VARIABLE_INT ? MPI_INT : MPI_DOUBLE;
  MPI_Op op;
  switch (handle) {
    case CCTKI_RED_SUM: op = MPI_SUM; break;
    case CCTKI_RED_MIN: op = MPI_MIN; break;
    case CCTKI_RED_MAX: op = MPI_MAX; break;
    case CCTKI_RED_PRODUCT: op = MPI_PROD; break;
    default: CCTKi_Fatal("CCTK_ReduceLocArrayToArray1D: unsupported reduction %s", CCTKi_ReductionName(handle));
  }
  MPI_Allreduce(in, out, n, dt, op, MPI_COMM_WORLD);
  return 0;
}
