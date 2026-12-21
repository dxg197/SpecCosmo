/* SpecCosmo standalone runtime: Fortran bindings of the flesh API
 * (gfortran/ifort conventions: lower case + trailing underscore, hidden
 * string lengths appended as size_t). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>

#include "cctki_runtime.h"

static char *fstr(const char *s, size_t len) {
  while (len > 0 && (s[len - 1] == ' ' || s[len - 1] == 0)) len--;
  char *r = malloc(len + 1);
  memcpy(r, s, len);
  r[len] = 0;
  return r;
}

#define GHP(p) ((cGH *)(*(p)))

void cctk_warn_(const int *level, const int *line, const char *file, const char *thorn, const char *msg, size_t lf,
                size_t lt, size_t lm) {
  char *f = fstr(file, lf), *t = fstr(thorn, lt), *m = fstr(msg, lm);
  CCTK_Warn(*level, *line, f, t, m);
  free(f); free(t); free(m);
}

void cctk_info_(const char *thorn, const char *msg, size_t lt, size_t lm) {
  char *t = fstr(thorn, lt), *m = fstr(msg, lm);
  CCTK_Info(t, m);
  free(t); free(m);
}

void cctk_paramwarn_(const char *thorn, const char *msg, size_t lt, size_t lm) {
  char *t = fstr(thorn, lt), *m = fstr(msg, lm);
  CCTK_ParamWarn(t, m);
  free(t); free(m);
}

void cctk_varindex_(int *ret, const char *name, size_t l) {
  char *n = fstr(name, l);
  *ret = CCTK_VarIndex(n);
  free(n);
}

void cctk_groupindex_(int *ret, const char *name, size_t l) {
  char *n = fstr(name, l);
  *ret = CCTK_GroupIndex(n);
  free(n);
}

void cctk_reductionhandle_(int *h, const char *name, size_t l) {
  char *n = fstr(name, l);
  *h = CCTK_ReductionHandle(n);
  free(n);
}

void cctk_reductionarrayhandle_(int *h, const char *name, size_t l) { cctk_reductionhandle_(h, name, l); }

void cctk_reduce_(int *ierr, CCTK_POINTER *gh, const int *proc, const int *handle, const int *nout, const int *outtype,
                  void *out, const int *nin, const int *vi) {
  if (*nin != 1) CCTKi_Fatal("Fortran CCTK_Reduce: only one input variable per call is supported");
  *ierr = CCTK_Reduce(GHP(gh), *proc, *handle, *nout, *outtype, out, 1, *vi);
}

/* CCTK_ReduceLocScalar: global reduction of one process-local value (e.g. a sum over a slab) */
void cctk_reducelocscalar_(int *ierr, CCTK_POINTER *gh, const int *proc, const int *handle, const void *in, void *out,
                           const int *type) {
  *ierr = CCTK_ReduceLocalScalar(GHP(gh), *proc, *handle, in, out, *type);
}

int cctk_equals_(CCTK_POINTER *a, const char *b, size_t lb) {
  char *s = fstr(b, lb);
  int r = CCTK_Equals((const char *)*a, s);
  free(s);
  return r;
}

int cctki_fequals_(CCTK_POINTER *a, const char *b, size_t lb) { return cctk_equals_(a, b, lb); }

int cctk_isthornactive_(const char *name, size_t l) {
  char *n = fstr(name, l);
  int r = CCTK_IsThornActive(n);
  free(n);
  return r;
}

int cctk_myproc_(CCTK_POINTER *gh) { (void)gh; return CCTKi_MyProc(); }
int cctk_nprocs_(CCTK_POINTER *gh) { (void)gh; return CCTKi_nProcs(); }
void cctk_barrier_(CCTK_POINTER *gh) { (void)gh; MPI_Barrier(MPI_COMM_WORLD); }

void cctk_coordrange_(int *ierr, CCTK_POINTER *gh, double *lo, double *hi, const int *dir, const char *name,
                      const char *sys, size_t ln, size_t ls) {
  char *n = fstr(name, ln), *s = fstr(sys, ls);
  *ierr = CCTK_CoordRange(GHP(gh), lo, hi, *dir, n, s);
  free(n); free(s);
}

static void group_query(int *ierr, CCTK_POINTER *gh, const int *n, int *arr, const char *group, size_t l, int what) {
  char *g = fstr(group, l);
  int gi = CCTK_GroupIndex(g);
  free(g);
  cGroupDynamicData d;
  if (gi < 0 || CCTK_GroupDynamicData(GHP(gh), gi, &d)) { *ierr = -1; return; }
  cGH *GH = GHP(gh);
  for (int i = 0; i < *n; i++) {
    switch (what) {
      case 0: arr[i] = (i < 6) ? d.bbox[i] : 0; break;
      case 1: arr[i] = (i < 3) ? d.gsh[i] : 1; break;
      case 2: arr[i] = (i < 3) ? d.lbnd[i] : 0; break;
      case 3: arr[i] = (i < 3) ? d.lsh[i] : 1; break;
      case 4: arr[i] = (i < 3) ? (CCTKi_groups[gi].gtype == CCTK_GF ? GH->cctk_ubnd[i] : d.lsh[i] - 1) : 0; break;
      case 5: arr[i] = (i < 3) ? d.nghostzones[i] : 0; break;
    }
  }
  *ierr = 0;
}

void cctk_groupbboxgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 0); }
void cctk_groupgshgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 1); }
void cctk_grouplbndgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 2); }
void cctk_grouplshgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 3); }
void cctk_groupubndgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 4); }
void cctk_groupnghostzonesgn_(int *ierr, CCTK_POINTER *gh, const int *n, int *a, const char *g, size_t l) { group_query(ierr, gh, n, a, g, l, 5); }

void cctk_syncgroup_(CCTK_POINTER *gh, const char *group, size_t l) {
  char *g = fstr(group, l);
  CCTK_SyncGroup(GHP(gh), g);
  free(g);
}

void cctk_registerbanner_(int *ierr, const char *banner, size_t l) {
  char *b = fstr(banner, l);
  *ierr = CCTK_RegisterBanner(b);
  free(b);
}

void cctk_parameterset_(int *ierr, const char *name, const char *thorn, const char *value, size_t ln, size_t lt, size_t lv) {
  char *n = fstr(name, ln), *t = fstr(thorn, lt), *v = fstr(value, lv);
  *ierr = CCTK_ParameterSet(n, t, v);
  free(n); free(t); free(v);
}
