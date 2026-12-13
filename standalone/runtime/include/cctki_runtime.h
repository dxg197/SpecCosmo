/* SpecCosmo standalone runtime: internal interfaces shared by the runtime
 * modules and the generated bindings. Not for use by physics code. */
#ifndef CCTKI_RUNTIME_H
#define CCTKI_RUNTIME_H

#include <stddef.h>
#include "cctk.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------- params */
enum { CCTKI_PT_REAL = 1, CCTKI_PT_INT, CCTKI_PT_BOOLEAN, CCTKI_PT_KEYWORD, CCTKI_PT_STRING };

typedef struct {
  const char *thorn, *impl, *name;
  int type;
  const char *access, *defval, *desc, *accumulator, *accumulator_base;
  void *ptr;
  int steerable;
  const char **ranges;          /* range, description, range, description, ..., NULL */
} cctki_param_desc;

typedef struct {
  const char *thorn, *impl;
  int infra;
  void (*groups)(void);
  void (*schedule)(void);
} cctki_thorn_desc;

extern const cctki_param_desc CCTKi_param_table[];
extern const cctki_thorn_desc CCTKi_thorn_table[];

void CCTKi_ParamsSetDefaults(void);
int  CCTKi_ParamsReadFile(const char *filename);
int  CCTKi_ParamsSetFromString(const char *thorn, const char *name, const char *value, int is_steer);
void CCTKi_ParamsFinalize(void);
const cctki_param_desc *CCTKi_ParamFind(const char *thorn, const char *name);
char *CCTKi_ParamValueString(const cctki_param_desc *p);
int  CCTKi_ParamWasSteered(const cctki_param_desc *p);
int  CCTKi_ParamWasSet(const cctki_param_desc *p);
void CCTKi_ParamsWrite(const char *filename);
const char *CCTKi_ParFileName(void);
char *CCTKi_ParFileContents(void);

/* --------------------------------------------------------------- groups */
#define CCTKI_MAX_VARS 4096

typedef struct {
  int gid;
  const char *thorn, *impl, *name, *access;
  int vartype, gtype;
  const char *distrib;
  int dim;
  int ntl_declared;
  int vectorlen;                 /* -1: not a vector group */
  int nvars;
  int size[3];                   /* ARRAY groups: global (=local, DISTRIB=CONSTANT) sizes */
  const char *tags;
  char **varnames;
  const char *desc;
  int firstvar;
  int ntl_active;                /* number of timelevels with storage */
  int checkpoint;                /* 0 if tagged Checkpoint="no" */
  size_t nelems;                 /* elements per variable per time level (local) */
  int registered;
} cctki_group;

typedef struct {
  int gid, k;
  char *name;
  char *fullname;                /* IMPL::name with IMPL upper case */
} cctki_var;

extern cctki_group CCTKi_groups[];
extern cctki_var  *CCTKi_vars;
extern int CCTKi_nvars, CCTKi_ngroups;
extern cGH *CCTKi_GH;

void CCTKi_RegisterGroup(int gid, const char *thorn, const char *impl, const char *name, const char *access,
                         int vartype, int gtype, const char *distrib, int dim, int ntl, int vectorlen,
                         const int *sizes, const char *tags, const char **varnames, const char *desc);
void CCTKi_FinishGroupRegistration(void);
void CCTKi_SetGroupStorage(int gid, int ntl);
void CCTKi_CycleTimeLevels(cGH *GH);
void CCTKi_FillPastTimeLevels(cGH *GH);
void *CCTKi_VarPtr(int vi, int tl);       /* allocates lazily within active levels */
size_t CCTKi_VarTypeSizeBytes(int vartype);
int  CCTKi_GroupIndexByName(const char *thorn_ctx, const char *name);
void CCTKi_ResolveVarOrGroupList(const char *list, int *vis, int *nvi, int maxv);

/* ----------------------------------------------------------- schedule */
void CCTKi_ScheduleSetThorn(const char *thorn, const char *impl);
void CCTKi_ScheduleStorage(int gid, int tl);
void CCTKi_ScheduleItem(int is_group, const char *name, const char *alias, int at, const char *where,
                        const char **before, const char **after, const char **whilev, const char **ifv,
                        const char **options, const int *storage, const int *sync, const char *lang,
                        void (*func)(cGH *const), const char *desc);
void CCTKi_ScheduleFinalize(void);
void CCTKi_SchedulePrint(void);
int CCTKi_ScheduleRunRoutine(const char *name, cGH *GH);
void CCTKi_ScheduleTraverse(const char *bin, cGH *GH);
void CCTKi_TimersReport(void);

/* --------------------------------------------------------------- grid */
typedef struct {
  int gsh[3];                    /* global grid size including ghost points */
  int ng[3];                     /* ghost zones */
  int periodic[3];
  int nprocs, rank;
  int *zstart, *zcount;          /* interior z-partition (in interior index space) per rank */
  size_t gf_capacity;            /* elements allocated per grid function time level */
  size_t gf_npoints;             /* local points lsh[0]*lsh[1]*lsh[2] */
  int reduce_include_boundary;
} cctki_grid;
extern cctki_grid CCTKi_grid;

void CCTKi_GridSetup(cGH *GH);
void CCTKi_SetCoordinates(cGH *GH);
void CCTKi_SyncGroups(const cGH *GH, int n, const int *gids);
void CCTKi_BoundaryApply(cGH *GH);
void CCTKi_BoundaryClear(void);
int  CCTKi_IsOwnedPoint(const cGH *GH, int i, int j, int k);
void CCTKi_OwnedRange(const cGH *GH, int imin[3], int imax[3]);
void CCTKi_ReductionRange(const cGH *GH, int imin[3], int imax[3]);

/* ---------------------------------------------------------- reductions */
enum { CCTKI_RED_MIN = 1, CCTKI_RED_MAX, CCTKI_RED_SUM, CCTKI_RED_AVG, CCTKI_RED_NORM1, CCTKI_RED_NORM2,
       CCTKI_RED_NORMINF, CCTKI_RED_COUNT, CCTKI_RED_SUMABS, CCTKI_RED_SUMSQ, CCTKI_RED_PRODUCT };
int CCTKi_ReduceVar(const cGH *GH, int handle, int vi, int tl, double *result);
const char *CCTKi_ReductionName(int handle);
int CCTKi_ReduceVarMulti(const cGH *GH, int vi, int nh, const int *handles, double *results);

/* ------------------------------------------------------------------ IO */
void CCTKi_IOInit(cGH *GH);
void CCTKi_OutputGH(cGH *GH);
void CCTKi_IOFinish(cGH *GH);
const char *CCTKi_OutDir(void);
int  CCTKi_Checkpoint(cGH *GH, const char *reason);
int  CCTKi_RecoverIfRequested(cGH *GH);    /* returns 1 if recovered */
void CCTKi_GatherGF(const cGH *GH, int vi, int tl, double *global);   /* rank 0 receives full array */

/* -------------------------------------------------------------- driver */
void CCTKi_BuiltinSchedule(const char *thorn);
void CCTKi_NaNCheckRoutine(cGH *const GH);
extern int CCTKi_terminate_flag;
double CCTKi_WallTime(void);

/* ------------------------------------------------------------- fortran */
#define CCTKI_FORTRAN_PREAMBLE \
  CCTK_POINTER cctki_ghp = (CCTK_POINTER)cctkGH; \
  int cctki_dim = cctkGH->cctk_dim; \
  CCTK_REAL cctki_dt = cctkGH->cctk_delta_time, cctki_t = cctkGH->cctk_time; \
  int cctki_it = cctkGH->cctk_iteration, cctki_timefac = cctkGH->cctk_timefac; \
  int cctki_convlevel = cctkGH->cctk_convlevel, cctki_convfac = cctkGH->cctk_convfac;
#define CCTKI_FORTRAN_CARGS \
  &cctki_dim, cctkGH->cctk_gsh, cctkGH->cctk_lsh, cctkGH->cctk_lbnd, cctkGH->cctk_ubnd, cctkGH->cctk_ash, \
  cctkGH->cctk_from, cctkGH->cctk_to, cctkGH->cctk_bbox, &cctki_dt, &cctki_t, cctkGH->cctk_delta_space, \
  cctkGH->cctk_origin_space, cctkGH->cctk_levfac, cctkGH->cctk_levoff, cctkGH->cctk_levoffdenom, \
  &cctki_timefac, &cctki_convlevel, &cctki_convfac, cctkGH->cctk_nghostzones, &cctki_it, &cctki_ghp, \
  &cctkGH->cctk_ash[0], &cctkGH->cctk_ash[1], &cctkGH->cctk_ash[2]

/* misc helpers */
char *CCTKi_Strdup(const char *s);
int CCTKi_Strcmpi(const char *a, const char *b);
/* GPU (gpu.c): whether the physics runs on the GPU, and memory reachable from it if so */
extern int CCTKi_gpu_physics;
extern int CCTKi_gpu_loops;
int CCTKi_GpuLoopSelected(const char *file, int line);
/* gpu.c: with the physics on the GPU, move all grid data to the CPU before routines that run
 * there (MHD_Analysis, output) and back afterwards; no-ops otherwise */
void CCTKi_GpuDataToHost(void);
void CCTKi_GpuDataToDevice(void);
int CCTKi_GpuReduce(const cGH *GH, const double *data, const int lo[3], const int hi[3], int weighted, double res[9]);
void CCTKi_ChooseGpuPhysics(int nprocs);
void *CCTKi_DataAlloc(size_t bytes);
void CCTKi_DataFree(void *p);
void *CCTKi_GpuMalloc(size_t bytes);
void CCTKi_GpuFree(void *p);
void CCTKi_GpuLoopFailed(const char *file, int line, const char *what) __attribute__((noreturn));
void CCTKi_Fatal(const char *fmt, ...) __attribute__((noreturn, format(printf,1,2)));
void CCTKi_Shutdown(int code) __attribute__((noreturn));

#ifdef __cplusplus
}
#endif
#endif
