/* SpecCosmo standalone runtime: Cactus-compatible flesh API (subset). */
#ifndef CCTK_H
#define CCTK_H

#include "cctk_Types.h"
#include "cctki_thorn.h"      /* per-thorn: CCTK_THORNSTRING */

#define CCTK_SCALAR 0
#define CCTK_GF     1
#define CCTK_ARRAY  2
#define CCTK_GF_TYPE_SCALAR CCTK_SCALAR
#define CCTK_GF_TYPE_GF     CCTK_GF
#define CCTK_GF_TYPE_ARRAY  CCTK_ARRAY

#define CCTK_WARN_ABORT    0
#define CCTK_WARN_ALERT    1
#define CCTK_WARN_COMPLAIN 2
#define CCTK_WARN_PICKY    3
#define CCTK_WARN_DEBUG    4

#ifdef FCODE
/* ------------------------------------------------------------------ Fortran */
#define CCTK_REAL REAL*8
#define CCTK_REAL8 REAL*8
#define CCTK_INT INTEGER*4
#define CCTK_INT4 INTEGER*4
#define CCTK_COMPLEX COMPLEX*16
#define CCTK_POINTER INTEGER*8
#define CCTK_POINTER_TO_CONST INTEGER*8
#define CCTK_STRING INTEGER*8
#define CCTK_WARN(a,b) CCTK_Warn(a,__LINE__,__FILE__,CCTK_THORNSTRING,b)
#define CCTK_ERROR(b) CCTK_Warn(0,__LINE__,__FILE__,CCTK_THORNSTRING,b)
#define CCTK_INFO(a) CCTK_Info(CCTK_THORNSTRING,a)
#define CCTK_PARAMWARN(a) CCTK_ParamWarn(CCTK_THORNSTRING,a)
#define CCTK_EQUALS(a,b) (CCTKi_FEquals(a,b).ne.0)
#define CCTK_PASS_FTOC CCTK_ARGUMENTS
#define _CCTK_FARGUMENTS cctk_dim, cctk_gsh, cctk_lsh, cctk_lbnd, cctk_ubnd, cctk_ash, cctk_from, cctk_to, cctk_bbox, cctk_delta_time, cctk_time, cctk_delta_space, cctk_origin_space, cctk_levfac, cctk_levoff, cctk_levoffdenom, cctk_timefac, cctk_convlevel, cctk_convfac, cctk_nghostzones, cctk_iteration, cctkGH, cctk_ash1, cctk_ash2, cctk_ash3
#define _DECLARE_CCTK_FARGUMENTS INTEGER cctk_dim; INTEGER cctk_gsh(3), cctk_lsh(3), cctk_lbnd(3), cctk_ubnd(3), cctk_ash(3), cctk_from(3), cctk_to(3), cctk_bbox(6); REAL*8 cctk_delta_time, cctk_time; REAL*8 cctk_delta_space(3), cctk_origin_space(3); INTEGER cctk_levfac(3), cctk_levoff(3), cctk_levoffdenom(3); INTEGER cctk_timefac, cctk_convlevel, cctk_convfac; INTEGER cctk_nghostzones(3); INTEGER cctk_iteration; INTEGER*8 cctkGH; INTEGER cctk_ash1, cctk_ash2, cctk_ash3

#else
/* ------------------------------------------------------------------ C */
#include <stdarg.h>
#include "cctki_groups.h"
#include "cctki_aliased.h"

#ifdef __cplusplus
#ifndef restrict
#define restrict __restrict__
#endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct cGH {
  int cctk_dim;
  int cctk_iteration;
  int cctk_gsh[3], cctk_lsh[3], cctk_lbnd[3], cctk_ubnd[3], cctk_ash[3];
  int cctk_from[3], cctk_to[3];
  int cctk_bbox[6];
  int cctk_nghostzones[3];
  int cctk_levfac[3], cctk_levoff[3], cctk_levoffdenom[3];
  int cctk_timefac, cctk_convlevel, cctk_convfac;
  CCTK_REAL cctk_delta_time;
  CCTK_REAL cctk_time;
  CCTK_REAL cctk_delta_space[3];
  CCTK_REAL cctk_origin_space[3];
  void ***data;           /* data[var][timelevel] */
} cGH;

typedef struct {
  int grouptype, vartype, disttype, stagtype, dim, numvars, numtimelevels;
  int vectorgroup, vectorlength, tagstable;
} cGroup;

typedef struct {
  int dim;
  const int *gsh, *lsh, *ash, *lbnd, *ubnd, *bbox, *nghostzones;
  int activetimelevels;
} cGroupDynamicData;

#define CCTK_ATTRIBUTE_UNUSED __attribute__((__unused__))
#define CCTKI_DECLARE_END do {} while (0);
#define CCTK_FILEVERSION(x)
#define CCTK_FNAME(x) x##_
#define CCTK_FCALL
#define CCTK_ALL_FACES ((CCTK_INT)-1)

#define CCTK_GFINDEX1D(GH,i) (i)
#define CCTK_GFINDEX2D(GH,i,j) ((i) + (GH)->cctk_ash[0]*(j))
#define CCTK_GFINDEX3D(GH,i,j,k) ((i) + (GH)->cctk_ash[0]*((j) + (GH)->cctk_ash[1]*(k)))
#define CCTK_VECTGFINDEX3D(GH,i,j,k,n) (CCTK_GFINDEX3D(GH,i,j,k) + (n)*(GH)->cctk_ash[0]*(GH)->cctk_ash[1]*(GH)->cctk_ash[2])
#define CCTK_DELTA_SPACE(d) (cctkGH->cctk_delta_space[d] / cctkGH->cctk_levfac[d])
#define CCTK_ORIGIN_SPACE(d) (cctkGH->cctk_origin_space[d] + CCTK_DELTA_SPACE(d) * cctkGH->cctk_levoff[d] / cctkGH->cctk_levoffdenom[d])
#define CCTK_DELTA_TIME (cctkGH->cctk_delta_time / cctkGH->cctk_timefac)
#define CCTK_MyProc(GH) CCTKi_MyProc()
#define CCTK_nProcs(GH) CCTKi_nProcs()
#define CCTK_EQUALS(a,b) (CCTK_Equals((a),(b)))
#define CCTK_PASS_CTOC cctkGH

#define CCTK_WARN(l,m) CCTK_Warn(l, __LINE__, __FILE__, CCTK_THORNSTRING, m)
#define CCTK_INFO(m) CCTK_Info(CCTK_THORNSTRING, m)
#define CCTK_ERROR(m) CCTK_Error(__LINE__, __FILE__, CCTK_THORNSTRING, m)
#define CCTK_PARAMWARN(m) CCTK_ParamWarn(CCTK_THORNSTRING, m)
#define CCTK_VINFO(...) CCTK_VInfo(CCTK_THORNSTRING, __VA_ARGS__)
#define CCTK_VWARN(l, ...) CCTK_VWarn(l, __LINE__, __FILE__, CCTK_THORNSTRING, __VA_ARGS__)
#define CCTK_VERROR(...) CCTK_VError(__LINE__, __FILE__, CCTK_THORNSTRING, __VA_ARGS__)

#define _DECLARE_CCTK_CARGUMENTS \
  int const cctk_dim CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_dim; \
  int const *const cctk_gsh CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_gsh; \
  int const *const cctk_lsh CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_lsh; \
  int const *const cctk_lbnd CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_lbnd; \
  int const *const cctk_ubnd CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_ubnd; \
  int const *const cctk_ash CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_ash; \
  int const *const cctk_from CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_from; \
  int const *const cctk_to CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_to; \
  int const *const cctk_bbox CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_bbox; \
  int const *const cctk_nghostzones CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_nghostzones; \
  int const *const cctk_levfac CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_levfac; \
  int const *const cctk_levoff CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_levoff; \
  int const *const cctk_levoffdenom CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_levoffdenom; \
  int const cctk_timefac CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_timefac; \
  int const cctk_convlevel CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_convlevel; \
  int const cctk_convfac CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_convfac; \
  int const cctk_iteration CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_iteration; \
  CCTK_REAL const cctk_delta_time CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_delta_time; \
  CCTK_REAL const cctk_time CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_time; \
  CCTK_REAL const *const cctk_delta_space CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_delta_space; \
  CCTK_REAL const *const cctk_origin_space CCTK_ATTRIBUTE_UNUSED = cctkGH->cctk_origin_space;

/* variables, groups */
void *CCTKi_VarDataPtrG(const cGH *GH, int gid, int k, int tl);
/* fast access used by DECLARE_CCTK_ARGUMENTS (a plain table lookup, as in Cactus) */
extern int *CCTKi_group_firstvar;
#define CCTKI_VARDATA(GH, gid, k, tl) \
  ((GH)->data[CCTKi_group_firstvar[gid] + (k)] ? (GH)->data[CCTKi_group_firstvar[gid] + (k)][tl] : (void *)0)
#define CCTKi_VarDataPtrFortran CCTKi_VarDataPtrG
int CCTK_VarIndex(const char *fullname);
int CCTK_GroupIndex(const char *fullname);
const char *CCTK_VarName(int vi);
char *CCTK_FullName(int vi);
char *CCTK_GroupName(int gi);
char *CCTK_GroupNameFromVarI(int vi);
const char *CCTK_ImpFromVarI(int vi);
int CCTK_GroupIndexFromVarI(int vi);
int CCTK_GroupIndexFromVar(const char *name);
int CCTK_FirstVarIndexI(int gi);
int CCTK_FirstVarIndex(const char *group);
int CCTK_NumVarsInGroupI(int gi);
int CCTK_NumVarsInGroup(const char *group);
int CCTK_NumVars(void);
int CCTK_NumGroups(void);
int CCTK_GroupTypeI(int gi);
int CCTK_GroupTypeFromVarI(int vi);
int CCTK_VarTypeI(int vi);
int CCTK_VarTypeSize(int vtype);
void *CCTK_VarDataPtrI(const cGH *GH, int tl, int vi);
void *CCTK_VarDataPtr(const cGH *GH, int tl, const char *fullname);
int CCTK_ActiveTimeLevelsVI(const cGH *GH, int vi);
int CCTK_ActiveTimeLevelsGI(const cGH *GH, int gi);
int CCTK_ActiveTimeLevelsVN(const cGH *GH, const char *name);
int CCTK_ActiveTimeLevelsGN(const cGH *GH, const char *name);
int CCTK_DeclaredTimeLevelsVI(int vi);
int CCTK_DeclaredTimeLevelsGI(int gi);
int CCTK_MaxTimeLevelsVI(int vi);
int CCTK_MaxTimeLevelsGI(int gi);
int CCTK_MaxActiveTimeLevelsVI(const cGH *GH, int vi);
int CCTK_MaxActiveTimeLevelsGI(const cGH *GH, int gi);
int CCTK_QueryGroupStorageI(const cGH *GH, int gi);
int CCTK_QueryGroupStorageB(const cGH *GH, int gi, const char *name);
int CCTK_QueryGroupStorage(const cGH *GH, const char *name);
int CCTK_GroupStorageIncrease(const cGH *GH, int n_groups, const int *groups, const int *timelevels, int *status);
int CCTK_GroupStorageDecrease(const cGH *GH, int n_groups, const int *groups, const int *timelevels, int *status);
int CCTK_EnableGroupStorage(const cGH *GH, const char *name);
int CCTK_DisableGroupStorage(const cGH *GH, const char *name);
int CCTK_GroupData(int gi, cGroup *group);
int CCTK_GroupDynamicData(const cGH *GH, int gi, cGroupDynamicData *data);
int CCTK_GroupgshGI(const cGH *GH, int dim, int *gsh, int gi);
int CCTK_GrouplshGI(const cGH *GH, int dim, int *lsh, int gi);
int CCTK_GroupTagsTableI(int gi);

/* communication */
int CCTK_SyncGroup(const cGH *GH, const char *group);
int CCTK_SyncGroupI(const cGH *GH, int gi);
int CCTK_SyncGroupsI(const cGH *GH, int n, const int *groups);
int CCTK_SyncGroupWithVar(const cGH *GH, const char *var);
int CCTK_SyncGroupWithVarI(const cGH *GH, int vi);
int CCTK_Barrier(const cGH *GH);
int CCTKi_MyProc(void);
int CCTKi_nProcs(void);

/* reductions */
int CCTK_ReductionHandle(const char *name);
int CCTK_ReductionArrayHandle(const char *name);
int CCTK_Reduce(const cGH *GH, int proc, int handle, int num_out, int outtype, void *outvals, int num_in, ...);
int CCTK_ReduceLocalScalar(const cGH *GH, int proc, int handle, const void *in, void *out, int type);
int CCTK_LocalArrayReductionHandle(const char *name);

/* coordinates */
int CCTK_CoordRange(const cGH *GH, CCTK_REAL *lower, CCTK_REAL *upper, int dir, const char *name, const char *system);
int CCTK_CoordSystemHandle(const char *system);

/* utilities */
int CCTK_Equals(const char *a, const char *b);
int CCTK_IsThornActive(const char *name);
int CCTK_IsImplementationActive(const char *name);
int CCTK_IsFunctionAliased(const char *name);
int CCTK_RegisterBanner(const char *banner);
int CCTK_Warn(int level, int line, const char *file, const char *thorn, const char *message);
int CCTK_VWarn(int level, int line, const char *file, const char *thorn, const char *format, ...) __attribute__((format(printf,5,6)));
int CCTK_Info(const char *thorn, const char *message);
int CCTK_VInfo(const char *thorn, const char *format, ...) __attribute__((format(printf,2,3)));
void CCTK_Error(int line, const char *file, const char *thorn, const char *message) __attribute__((noreturn));
void CCTK_VError(int line, const char *file, const char *thorn, const char *format, ...) __attribute__((noreturn, format(printf,4,5)));
int CCTK_ParamWarn(const char *thorn, const char *message);
int CCTK_ParameterSet(const char *name, const char *thorn, const char *value);
int CCTK_GroupashGI(const cGH *GH, int dim, int *ash, int gi);
int CCTK_GroupashVI(const cGH *GH, int dim, int *ash, int vi);
int CCTK_GrouplshVI(const cGH *GH, int dim, int *lsh, int vi);
int CCTK_GroupgshVI(const cGH *GH, int dim, int *gsh, int vi);
int CCTK_GroupDimI(int gi);
int CCTK_GroupDimFromVarI(int vi);
int CCTK_ReduceLocArrayToArray1D(const cGH *GH, int proc, int handle, const void *in, void *out, int n, int type);
#define CCTK_VALID_NOWHERE 0
#define CCTK_VALID_INTERIOR 1
#define CCTK_VALID_GHOSTS 2
#define CCTK_VALID_BOUNDARY 4
#define CCTK_VALID_EVERYWHERE (CCTK_VALID_INTERIOR | CCTK_VALID_GHOSTS | CCTK_VALID_BOUNDARY)
const void *CCTK_ParameterGet(const char *name, const char *thorn, int *type);
char *CCTK_ParameterValString(const char *name, const char *thorn);
int CCTK_ParameterFilename(int len, char *filename);
CCTK_REAL CCTK_RunTime(void);
int CCTK_TerminateNext(const cGH *GH);
int CCTK_Exit(const cGH *GH, int retval);
int CCTK_Abort(const cGH *GH, int retval);
int CCTK_IsGHComplete(void);

#ifdef __cplusplus
}
#endif

#endif /* FCODE */
#endif /* CCTK_H */
