/* SpecCosmo standalone runtime: variable/group registry, storage, and the
 * Cactus flesh query API used by the physics thorns and MoL. */
#include <ctype.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <mpi.h>

#include "cctki_runtime.h"
#include "speccosmo_specderiv.h"
#include "util_String.h"

#define MAXGROUPS 512
cctki_group CCTKi_groups[MAXGROUPS];
cctki_var *CCTKi_vars = NULL;
int CCTKi_nvars = 0, CCTKi_ngroups = 0;
cGH *CCTKi_GH = NULL;

/* -------------------------------------------------------------- helpers */
char *CCTKi_Strdup(const char *s) {
  if (!s) return NULL;
  size_t n = strlen(s) + 1;
  char *r = malloc(n);
  memcpy(r, s, n);
  return r;
}

int CCTKi_Strcmpi(const char *a, const char *b) {
  for (;; a++, b++) {
    int ca = tolower((unsigned char)*a), cb = tolower((unsigned char)*b);
    if (ca != cb) return ca - cb;
    if (!ca) return 0;
  }
}

int Util_StrCmpi(const char *a, const char *b) { return CCTKi_Strcmpi(a, b); }
int Util_StrMemCmpi(const char *a, const char *b, unsigned long n) {
  for (unsigned long i = 0; i < n; i++) {
    int ca = tolower((unsigned char)a[i]), cb = tolower((unsigned char)b[i]);
    if (ca != cb) return ca - cb;
    if (!ca) return 0;
  }
  return 0;
}
char *Util_Strdup(const char *s) { return CCTKi_Strdup(s); }
int Util_snprintf(char *str, unsigned long count, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  int r = vsnprintf(str, count, fmt, ap);
  va_end(ap);
  return r;
}

int CCTK_Equals(const char *a, const char *b) {
  if (!a || !b) return 0;
  return CCTKi_Strcmpi(a, b) == 0;
}

static int myrank(void) {
  int r = 0, init = 0;
  MPI_Initialized(&init);
  if (init) MPI_Comm_rank(MPI_COMM_WORLD, &r);
  return r;
}

int CCTKi_MyProc(void) { return myrank(); }
int CCTKi_nProcs(void) {
  int n = 1, init = 0;
  MPI_Initialized(&init);
  if (init) MPI_Comm_size(MPI_COMM_WORLD, &n);
  return n;
}

/* ------------------------------------------------------- warnings / info */
static int warn_level_shown(void) {
  static int lvl = -2;
  if (lvl == -2) {
    const char *e = getenv("SPECCOSMO_WARN_LEVEL");
    lvl = e ? atoi(e) : 1;
  }
  return lvl;
}

int CCTK_Warn(int level, int line, const char *file, const char *thorn, const char *message) {
  if (level <= warn_level_shown() || level == 0) {
    fprintf(stderr, "WARNING level %d from process %d in thorn %s, file %s:%d:\n  -> %s\n", level, myrank(),
            thorn ? thorn : "?", file ? file : "?", line, message ? message : "");
    fflush(stderr);
  }
  if (level == 0) {
    fprintf(stderr, "Aborting the simulation because of a level 0 warning.\n");
    fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, 1);
    exit(1);
  }
  return 0;
}

int CCTK_VWarn(int level, int line, const char *file, const char *thorn, const char *format, ...) {
  char buf[4096];
  va_list ap;
  va_start(ap, format);
  vsnprintf(buf, sizeof buf, format, ap);
  va_end(ap);
  return CCTK_Warn(level, line, file, thorn, buf);
}

void CCTK_Error(int line, const char *file, const char *thorn, const char *message) {
  CCTK_Warn(0, line, file, thorn, message);
  exit(1);
}

void CCTK_VError(int line, const char *file, const char *thorn, const char *format, ...) {
  char buf[4096];
  va_list ap;
  va_start(ap, format);
  vsnprintf(buf, sizeof buf, format, ap);
  va_end(ap);
  CCTK_Warn(0, line, file, thorn, buf);
  exit(1);
}

int CCTK_Info(const char *thorn, const char *message) {
  if (myrank() == 0) {
    printf("INFO (%s): %s\n", thorn ? thorn : "?", message ? message : "");
    fflush(stdout);
  }
  return 0;
}

int CCTK_VInfo(const char *thorn, const char *format, ...) {
  char buf[4096];
  va_list ap;
  va_start(ap, format);
  vsnprintf(buf, sizeof buf, format, ap);
  va_end(ap);
  return CCTK_Info(thorn, buf);
}

int CCTK_ParamWarn(const char *thorn, const char *message) {
  fprintf(stderr, "PARAMETER ERROR (%s): %s\n", thorn, message);
  CCTKi_Fatal("Parameter check failed");
}

void CCTKi_Fatal(const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  fprintf(stderr, "speccosmo: error: ");
  vfprintf(stderr, fmt, ap);
  fprintf(stderr, "\n");
  va_end(ap);
  fflush(stderr);
  int init = 0;
  MPI_Initialized(&init);
  if (init) MPI_Abort(MPI_COMM_WORLD, 1);
  exit(1);
}

int CCTK_RegisterBanner(const char *banner) {
  if (myrank() == 0 && banner) {
    printf("--------------------------------------------------------------------------------\n%s\n"
           "--------------------------------------------------------------------------------\n", banner);
    fflush(stdout);
  }
  return 0;
}

/* ---------------------------------------------------- name hash table */
typedef struct { char *key; int value; } hentry;
static hentry *vhash = NULL, *ghash = NULL;
static int vhash_size = 0, ghash_size = 0;

static unsigned long hstr(const char *s) {
  unsigned long h = 5381;
  for (; *s; s++) h = h * 33 + (unsigned long)tolower((unsigned char)*s);
  return h;
}

static void hput(hentry **tab, int *size, const char *key, int value) {
  if (*size == 0) {
    *size = 16384;
    *tab = calloc((size_t)*size, sizeof(hentry));
  }
  unsigned long h = hstr(key) & (unsigned long)(*size - 1);
  while ((*tab)[h].key) {
    if (CCTKi_Strcmpi((*tab)[h].key, key) == 0) return; /* first registration wins */
    h = (h + 1) & (unsigned long)(*size - 1);
  }
  (*tab)[h].key = CCTKi_Strdup(key);
  (*tab)[h].value = value;
}

static int hget(hentry *tab, int size, const char *key) {
  if (!size || !key) return -1;
  unsigned long h = hstr(key) & (unsigned long)(size - 1);
  while (tab[h].key) {
    if (CCTKi_Strcmpi(tab[h].key, key) == 0) return tab[h].value;
    h = (h + 1) & (unsigned long)(size - 1);
  }
  return -1;
}

/* ---------------------------------------------------- group registration */
static int has_tag_checkpoint_no(const char *tags) {
  if (!tags) return 0;
  const char *p = tags;
  while ((p = strstr(p, "heckpoint")) != NULL) {
    const char *q = p + 9;
    while (*q == ' ' || *q == '=' || *q == '"' || *q == '\'') q++;
    if (CCTKi_Strcmpi(q, "no") == 0 || strncmp(q, "no", 2) == 0) return 1;
    p = q;
  }
  return 0;
}

void CCTKi_RegisterGroup(int gid, const char *thorn, const char *impl, const char *name, const char *access,
                         int vartype, int gtype, const char *distrib, int dim, int ntl, int vectorlen,
                         const int *sizes, const char *tags, const char **varnames, const char *desc) {
  if (gid >= MAXGROUPS) CCTKi_Fatal("too many groups");
  cctki_group *g = &CCTKi_groups[gid];
  memset(g, 0, sizeof *g);
  g->gid = gid;
  g->thorn = thorn;
  g->impl = impl;
  g->name = name;
  g->access = access;
  g->vartype = vartype;
  g->gtype = gtype;
  g->distrib = distrib;
  g->dim = dim;
  g->ntl_declared = ntl < 1 ? 1 : ntl;
  g->vectorlen = vectorlen;
  g->tags = tags;
  g->desc = desc;
  g->checkpoint = !has_tag_checkpoint_no(tags);
  int nnames = 0;
  while (varnames[nnames]) nnames++;
  if (vectorlen >= 0) {
    if (nnames != 1) CCTKi_Fatal("vector group %s must have exactly one variable", name);
    g->nvars = vectorlen;
    g->varnames = malloc(sizeof(char *) * (size_t)(vectorlen > 0 ? vectorlen : 1));
    for (int i = 0; i < vectorlen; i++) {
      char buf[256];
      snprintf(buf, sizeof buf, "%s[%d]", varnames[0], i);
      g->varnames[i] = CCTKi_Strdup(buf);
    }
  } else {
    g->nvars = nnames;
    g->varnames = malloc(sizeof(char *) * (size_t)(nnames ? nnames : 1));
    for (int i = 0; i < nnames; i++) g->varnames[i] = CCTKi_Strdup(varnames[i]);
  }
  for (int d = 0; d < 3; d++) g->size[d] = 1;
  if (gtype == CCTK_ARRAY)
    for (int d = 0; d < dim && d < 3 && sizes[d] > 0; d++) g->size[d] = sizes[d];
  g->registered = 1;
  if (gid + 1 > CCTKi_ngroups) CCTKi_ngroups = gid + 1;
}

static void upper_impl(char *dst, const char *impl) {
  for (; *impl; impl++) *dst++ = (char)toupper((unsigned char)*impl);
  *dst = 0;
}

int *CCTKi_group_firstvar = NULL;

void CCTKi_FinishGroupRegistration(void) {
  int nv = 0;
  for (int g = 0; g < CCTKi_ngroups; g++) {
    if (!CCTKi_groups[g].registered) CCTKi_Fatal("group %d not registered", g);
    nv += CCTKi_groups[g].nvars;
  }
  CCTKi_vars = calloc((size_t)(nv ? nv : 1), sizeof(cctki_var));
  CCTKi_nvars = nv;
  int vi = 0;
  for (int g = 0; g < CCTKi_ngroups; g++) {
    cctki_group *G = &CCTKi_groups[g];
    G->firstvar = vi;
    if (!CCTKi_group_firstvar) CCTKi_group_firstvar = calloc((size_t)CCTKi_ngroups + 1, sizeof(int));
    CCTKi_group_firstvar[g] = vi;
    char up[256], key[512];
    upper_impl(up, G->impl);
    snprintf(key, sizeof key, "%s::%s", G->impl, G->name);
    hput(&ghash, &ghash_size, key, g);
    snprintf(key, sizeof key, "%s::%s", G->thorn, G->name);
    hput(&ghash, &ghash_size, key, g);
    for (int k = 0; k < G->nvars; k++, vi++) {
      cctki_var *V = &CCTKi_vars[vi];
      V->gid = g;
      V->k = k;
      V->name = G->varnames[k];
      snprintf(key, sizeof key, "%s::%s", up, V->name);
      V->fullname = CCTKi_Strdup(key);
      hput(&vhash, &vhash_size, key, vi);
      snprintf(key, sizeof key, "%s::%s", G->thorn, V->name);
      hput(&vhash, &vhash_size, key, vi);
    }
  }
}

/* -------------------------------------------------------------- storage */
size_t CCTKi_VarTypeSizeBytes(int vartype) {
  switch (vartype) {
    case CCTK_VARIABLE_REAL:
    case CCTK_VARIABLE_REAL8: return sizeof(CCTK_REAL);
    case CCTK_VARIABLE_INT:
    case CCTK_VARIABLE_INT4: return sizeof(CCTK_INT);
    case CCTK_VARIABLE_COMPLEX: return 2 * sizeof(double);
    case CCTK_VARIABLE_BYTE:
    case CCTK_VARIABLE_CHAR: return 1;
    case CCTK_VARIABLE_POINTER: return sizeof(void *);
  }
  return 8;
}

int CCTK_VarTypeSize(int vtype) { return (int)CCTKi_VarTypeSizeBytes(vtype); }

static size_t group_nelems(const cctki_group *G) {
  if (G->gtype == CCTK_GF) return CCTKi_grid.gf_capacity;
  if (G->gtype == CCTK_SCALAR) return 1;
  return (size_t)G->size[0] * (size_t)G->size[1] * (size_t)G->size[2];
}

static void *alloc_level(const cctki_group *G) {
  size_t bytes = group_nelems(G) * CCTKi_VarTypeSizeBytes(G->vartype);
  if (bytes < 64) bytes = 64;
  void *p = CCTKi_DataAlloc(bytes);
  if (!p) CCTKi_Fatal("out of memory allocating %s (%zu bytes)", G->name, bytes);
  memset(p, 0, bytes);
  return p;
}

static int lazy_group(const cctki_group *G) { return G->ntl_declared > 3; }

void CCTKi_SetGroupStorage(int gid, int ntl) {
  cctki_group *G = &CCTKi_groups[gid];
  cGH *GH = CCTKi_GH;
  if (ntl > G->ntl_declared) ntl = G->ntl_declared;
  if (ntl < 0) ntl = 0;
  G->nelems = group_nelems(G);
  for (int k = 0; k < G->nvars; k++) {
    int vi = G->firstvar + k;
    if (!GH->data[vi]) GH->data[vi] = calloc((size_t)G->ntl_declared, sizeof(void *));
    for (int tl = 0; tl < G->ntl_declared; tl++) {
      if (tl < ntl) {
        if (!GH->data[vi][tl] && (!lazy_group(G) || tl == 0)) GH->data[vi][tl] = alloc_level(G);
      } else if (GH->data[vi][tl]) {
        CCTKi_DataFree(GH->data[vi][tl]);
        GH->data[vi][tl] = NULL;
      }
    }
  }
  G->ntl_active = ntl;
}

void *CCTKi_VarPtr(int vi, int tl) {
  if (vi < 0 || vi >= CCTKi_nvars) return NULL;
  cctki_group *G = &CCTKi_groups[CCTKi_vars[vi].gid];
  cGH *GH = CCTKi_GH;
  if (tl < 0 || tl >= G->ntl_active || !GH->data[vi]) return NULL;
  if (!GH->data[vi][tl]) GH->data[vi][tl] = alloc_level(G);
  return GH->data[vi][tl];
}

void *CCTKi_VarDataPtrG(const cGH *GH, int gid, int k, int tl) {
  (void)GH;
  cctki_group *G = &CCTKi_groups[gid];
  if (k >= G->nvars) return NULL;
  return CCTKi_VarPtr(G->firstvar + k, tl);
}

void CCTKi_CycleTimeLevels(cGH *GH) {
  for (int g = 0; g < CCTKi_ngroups; g++) {
    cctki_group *G = &CCTKi_groups[g];
    if (G->ntl_active < 2 || lazy_group(G)) continue;
    if (G->gtype == CCTK_ARRAY) continue;
    int n = G->ntl_active;
    for (int k = 0; k < G->nvars; k++) {
      void **d = GH->data[G->firstvar + k];
      void *oldest = d[n - 1];
      for (int tl = n - 1; tl > 0; tl--) d[tl] = d[tl - 1];
      d[0] = oldest;
    }
  }
}

/* Carpet::init_fill_timelevels: after initial data, copy the current time level into the past
 * ones, so that a routine reading a past level in the first steps sees the initial data. */
void CCTKi_FillPastTimeLevels(cGH *GH) {
  (void)GH;
  for (int g = 0; g < CCTKi_ngroups; g++) {
    cctki_group *G = &CCTKi_groups[g];
    if (G->ntl_active < 2 || lazy_group(G) || G->gtype == CCTK_ARRAY) continue;
    size_t bytes = group_nelems(G) * CCTKi_VarTypeSizeBytes(G->vartype);
    for (int k = 0; k < G->nvars; k++)
      for (int tl = 1; tl < G->ntl_active; tl++)
        memcpy(CCTKi_VarPtr(G->firstvar + k, tl), CCTKi_VarPtr(G->firstvar + k, 0), bytes);
  }
}

/* ------------------------------------------------------- query functions */
static const char *strip_ws(const char *s, char *buf, size_t n) {
  while (*s && isspace((unsigned char)*s)) s++;
  snprintf(buf, n, "%s", s);
  size_t l = strlen(buf);
  while (l && isspace((unsigned char)buf[l - 1])) buf[--l] = 0;
  return buf;
}

int CCTK_VarIndex(const char *fullname) {
  char buf[512];
  if (!fullname) return -1;
  return hget(vhash, vhash_size, strip_ws(fullname, buf, sizeof buf));
}

int CCTK_GroupIndex(const char *fullname) {
  char buf[512];
  if (!fullname) return -1;
  return hget(ghash, ghash_size, strip_ws(fullname, buf, sizeof buf));
}

int CCTKi_GroupIndexByName(const char *thorn_ctx, const char *name) {
  int g = CCTK_GroupIndex(name);
  if (g >= 0 || !thorn_ctx || strstr(name, "::")) return g;
  char key[512];
  snprintf(key, sizeof key, "%s::%s", thorn_ctx, name);
  return CCTK_GroupIndex(key);
}

const char *CCTK_VarName(int vi) { return (vi >= 0 && vi < CCTKi_nvars) ? CCTKi_vars[vi].name : NULL; }

char *CCTK_FullName(int vi) {
  return (vi >= 0 && vi < CCTKi_nvars) ? CCTKi_Strdup(CCTKi_vars[vi].fullname) : NULL;
}

char *CCTK_GroupName(int gi) {
  if (gi < 0 || gi >= CCTKi_ngroups) return NULL;
  char up[256], buf[512];
  upper_impl(up, CCTKi_groups[gi].impl);
  snprintf(buf, sizeof buf, "%s::%s", up, CCTKi_groups[gi].name);
  return CCTKi_Strdup(buf);
}

char *CCTK_GroupNameFromVarI(int vi) {
  return (vi >= 0 && vi < CCTKi_nvars) ? CCTK_GroupName(CCTKi_vars[vi].gid) : NULL;
}

const char *CCTK_ImpFromVarI(int vi) {
  return (vi >= 0 && vi < CCTKi_nvars) ? CCTKi_groups[CCTKi_vars[vi].gid].impl : NULL;
}

int CCTK_GroupIndexFromVarI(int vi) { return (vi >= 0 && vi < CCTKi_nvars) ? CCTKi_vars[vi].gid : -1; }
int CCTK_GroupIndexFromVar(const char *name) { return CCTK_GroupIndexFromVarI(CCTK_VarIndex(name)); }
int CCTK_FirstVarIndexI(int gi) { return (gi >= 0 && gi < CCTKi_ngroups && CCTKi_groups[gi].nvars > 0) ? CCTKi_groups[gi].firstvar : -1; }
int CCTK_FirstVarIndex(const char *group) { return CCTK_FirstVarIndexI(CCTK_GroupIndex(group)); }
int CCTK_NumVarsInGroupI(int gi) { return (gi >= 0 && gi < CCTKi_ngroups) ? CCTKi_groups[gi].nvars : -1; }
int CCTK_NumVarsInGroup(const char *group) { return CCTK_NumVarsInGroupI(CCTK_GroupIndex(group)); }
int CCTK_NumVars(void) { return CCTKi_nvars; }
int CCTK_NumGroups(void) { return CCTKi_ngroups; }
int CCTK_GroupTypeI(int gi) { return (gi >= 0 && gi < CCTKi_ngroups) ? CCTKi_groups[gi].gtype : -1; }
int CCTK_GroupTypeFromVarI(int vi) { return CCTK_GroupTypeI(CCTK_GroupIndexFromVarI(vi)); }
int CCTK_VarTypeI(int vi) { return (vi >= 0 && vi < CCTKi_nvars) ? CCTKi_groups[CCTKi_vars[vi].gid].vartype : -1; }

void *CCTK_VarDataPtrI(const cGH *GH, int tl, int vi) { (void)GH; return CCTKi_VarPtr(vi, tl); }
void *CCTK_VarDataPtr(const cGH *GH, int tl, const char *fullname) { return CCTK_VarDataPtrI(GH, tl, CCTK_VarIndex(fullname)); }

int CCTK_ActiveTimeLevelsGI(const cGH *GH, int gi) { (void)GH; return (gi >= 0 && gi < CCTKi_ngroups) ? CCTKi_groups[gi].ntl_active : -1; }
int CCTK_ActiveTimeLevelsVI(const cGH *GH, int vi) { return CCTK_ActiveTimeLevelsGI(GH, CCTK_GroupIndexFromVarI(vi)); }
int CCTK_ActiveTimeLevelsVN(const cGH *GH, const char *name) { return CCTK_ActiveTimeLevelsVI(GH, CCTK_VarIndex(name)); }
int CCTK_ActiveTimeLevelsGN(const cGH *GH, const char *name) { return CCTK_ActiveTimeLevelsGI(GH, CCTK_GroupIndex(name)); }
int CCTK_DeclaredTimeLevelsGI(int gi) { return (gi >= 0 && gi < CCTKi_ngroups) ? CCTKi_groups[gi].ntl_declared : -1; }
int CCTK_DeclaredTimeLevelsVI(int vi) { return CCTK_DeclaredTimeLevelsGI(CCTK_GroupIndexFromVarI(vi)); }
int CCTK_MaxTimeLevelsGI(int gi) { return CCTK_DeclaredTimeLevelsGI(gi); }
int CCTK_MaxTimeLevelsVI(int vi) { return CCTK_DeclaredTimeLevelsVI(vi); }
int CCTK_MaxActiveTimeLevelsGI(const cGH *GH, int gi) { return CCTK_ActiveTimeLevelsGI(GH, gi); }
int CCTK_MaxActiveTimeLevelsVI(const cGH *GH, int vi) { return CCTK_ActiveTimeLevelsVI(GH, vi); }
int CCTK_QueryGroupStorageI(const cGH *GH, int gi) { return CCTK_ActiveTimeLevelsGI(GH, gi) > 0; }
int CCTK_QueryGroupStorage(const cGH *GH, const char *name) { return CCTK_QueryGroupStorageI(GH, CCTK_GroupIndex(name)); }
int CCTK_QueryGroupStorageB(const cGH *GH, int gi, const char *name) {
  return CCTK_QueryGroupStorageI(GH, gi >= 0 ? gi : CCTK_GroupIndex(name));
}

int CCTK_GroupStorageIncrease(const cGH *GH, int n_groups, const int *groups, const int *timelevels, int *status) {
  (void)GH;
  int total = 0;
  for (int i = 0; i < n_groups; i++) {
    int gi = groups[i];
    if (gi < 0 || gi >= CCTKi_ngroups) continue;
    int prev = CCTKi_groups[gi].ntl_active;
    if (status) status[i] = prev;
    int want = timelevels ? timelevels[i] : CCTKi_groups[gi].ntl_declared;
    if (want > prev) CCTKi_SetGroupStorage(gi, want);
    total += CCTKi_groups[gi].ntl_active;
  }
  return total;
}

int CCTK_GroupStorageDecrease(const cGH *GH, int n_groups, const int *groups, const int *timelevels, int *status) {
  (void)GH;
  int total = 0;
  for (int i = 0; i < n_groups; i++) {
    int gi = groups[i];
    if (gi < 0 || gi >= CCTKi_ngroups) continue;
    int prev = CCTKi_groups[gi].ntl_active;
    if (status) status[i] = prev;
    int want = timelevels ? timelevels[i] : 0;
    if (want < prev) CCTKi_SetGroupStorage(gi, want);
    total += CCTKi_groups[gi].ntl_active;
  }
  return total;
}

int CCTK_EnableGroupStorage(const cGH *GH, const char *name) {
  int gi = CCTK_GroupIndex(name);
  if (gi < 0) return -1;
  int tl = CCTKi_groups[gi].ntl_declared;
  return CCTK_GroupStorageIncrease(GH, 1, &gi, &tl, NULL) >= 0 ? 0 : -1;
}

int CCTK_DisableGroupStorage(const cGH *GH, const char *name) {
  int gi = CCTK_GroupIndex(name);
  if (gi < 0) return -1;
  int tl = 0;
  return CCTK_GroupStorageDecrease(GH, 1, &gi, &tl, NULL) >= 0 ? 0 : -1;
}

int CCTK_GroupData(int gi, cGroup *group) {
  if (gi < 0 || gi >= CCTKi_ngroups || !group) return -1;
  cctki_group *G = &CCTKi_groups[gi];
  memset(group, 0, sizeof *group);
  group->grouptype = G->gtype;
  group->vartype = G->vartype;
  group->disttype = 0;
  group->dim = G->dim;
  group->numvars = G->nvars;
  group->numtimelevels = G->ntl_declared;
  group->vectorgroup = G->vectorlen >= 0;
  group->vectorlength = G->vectorlen >= 0 ? G->vectorlen : 1;
  group->tagstable = -1;
  return 0;
}

int CCTK_GroupTagsTableI(int gi) { (void)gi; return -1; }

static int scalar_shape[3] = {1, 1, 1};
static int zeros6[6] = {0, 0, 0, 0, 0, 0};

int CCTK_GroupDynamicData(const cGH *GH, int gi, cGroupDynamicData *data) {
  if (gi < 0 || gi >= CCTKi_ngroups || !data) return -1;
  cctki_group *G = &CCTKi_groups[gi];
  memset(data, 0, sizeof *data);
  data->dim = G->dim;
  data->activetimelevels = G->ntl_active;
  if (G->gtype == CCTK_GF) {
    data->gsh = GH->cctk_gsh;
    data->lsh = GH->cctk_lsh;
    data->ash = GH->cctk_ash;
    data->lbnd = GH->cctk_lbnd;
    data->ubnd = GH->cctk_ubnd;
    data->bbox = GH->cctk_bbox;
    data->nghostzones = GH->cctk_nghostzones;
  } else if (G->gtype == CCTK_ARRAY) {
    data->gsh = G->size;
    data->lsh = G->size;
    data->ash = G->size;
    data->lbnd = zeros6;
    data->ubnd = G->size; /* not exactly ubnd, unused */
    data->bbox = zeros6;
    data->nghostzones = zeros6;
  } else {
    data->gsh = data->lsh = data->ash = scalar_shape;
    data->lbnd = data->ubnd = data->bbox = data->nghostzones = zeros6;
  }
  return 0;
}

int CCTK_GroupgshGI(const cGH *GH, int dim, int *gsh, int gi) {
  cGroupDynamicData d;
  if (CCTK_GroupDynamicData(GH, gi, &d)) return -1;
  for (int i = 0; i < dim; i++) gsh[i] = d.gsh[i];
  return 0;
}

int CCTK_GrouplshGI(const cGH *GH, int dim, int *lsh, int gi) {
  cGroupDynamicData d;
  if (CCTK_GroupDynamicData(GH, gi, &d)) return -1;
  for (int i = 0; i < dim; i++) lsh[i] = d.lsh[i];
  return 0;
}

int CCTK_GroupashGI(const cGH *GH, int dim, int *ash, int gi) { return CCTK_GrouplshGI(GH, dim, ash, gi); }
int CCTK_GroupashVI(const cGH *GH, int dim, int *ash, int vi) { return CCTK_GrouplshGI(GH, dim, ash, CCTK_GroupIndexFromVarI(vi)); }
int CCTK_GrouplshVI(const cGH *GH, int dim, int *lsh, int vi) { return CCTK_GrouplshGI(GH, dim, lsh, CCTK_GroupIndexFromVarI(vi)); }
int CCTK_GroupgshVI(const cGH *GH, int dim, int *gsh, int vi) { return CCTK_GroupgshGI(GH, dim, gsh, CCTK_GroupIndexFromVarI(vi)); }
int CCTK_GroupDimI(int gi) { return (gi >= 0 && gi < CCTKi_ngroups) ? CCTKi_groups[gi].dim : -1; }
int CCTK_GroupDimFromVarI(int vi) { return CCTK_GroupDimI(CCTK_GroupIndexFromVarI(vi)); }

/* Resolve a space separated list of "impl::var", "impl::group" or "impl::group[...]"
 * names into variable indices. */
void CCTKi_ResolveVarOrGroupList(const char *list, int *vis, int *nvi, int maxv) {
  *nvi = 0;
  if (!list) return;
  char *s = CCTKi_Strdup(list), *save = NULL;
  for (char *tok = strtok_r(s, " \t\n,", &save); tok; tok = strtok_r(NULL, " \t\n,", &save)) {
    char *br = strchr(tok, '{');
    if (br) *br = 0; /* drop option strings like var{out_every=10} */
    if (!*tok) continue;
    int vi = CCTK_VarIndex(tok);
    if (vi >= 0) {
      if (*nvi < maxv) vis[(*nvi)++] = vi;
      continue;
    }
    int gi = CCTK_GroupIndex(tok);
    if (gi >= 0) {
      for (int k = 0; k < CCTKi_groups[gi].nvars && *nvi < maxv; k++) vis[(*nvi)++] = CCTKi_groups[gi].firstvar + k;
      continue;
    }
    if (myrank() == 0) fprintf(stderr, "WARNING: unknown variable or group '%s' in output/check list (ignored)\n", tok);
  }
  free(s);
}

/* ---------------------------------------------------------- activation */
int CCTK_IsThornActive(const char *name) {
  for (const cctki_thorn_desc *t = CCTKi_thorn_table; t->thorn; t++)
    if (CCTK_Equals(t->thorn, name)) return 1;
  return 0;
}

int CCTK_IsImplementationActive(const char *name) {
  for (const cctki_thorn_desc *t = CCTKi_thorn_table; t->thorn; t++)
    if (CCTK_Equals(t->impl, name)) return 1;
  return 0;
}

int CCTK_IsFunctionAliased(const char *name) {
  static const char *aliased[] = {
      "MoLRegisterEvolved", "MoLRegisterEvolvedSlow", "MoLRegisterConstrained", "MoLRegisterSaveAndRestore",
      "MoLRegisterEvolvedGroup", "MoLRegisterEvolvedGroupSlow", "MoLRegisterConstrainedGroup",
      "MoLRegisterSaveAndRestoreGroup", "MoLChangeToEvolved", "MoLChangeToEvolvedSlow", "MoLChangeToConstrained",
      "MoLChangeToSaveAndRestore", "MoLChangeToNone", "MoLQueryEvolvedRHS", "MoLNumIntegratorSubsteps",
      "Boundary_SelectVarForBC", "Boundary_SelectGroupForBC", "Boundary_SelectVarForBCI",
      "Boundary_SelectGroupForBCI", "CheckVarsForNaN", "EnableProlongating", "GetRefinementLevel", NULL};
  if (CCTKi_gpu_physics && (!strcmp(name, "Device_GetDevice") || !strcmp(name, "LinearCombination"))) return 1;
  for (int i = 0; aliased[i]; i++)
    if (strcmp(aliased[i], name) == 0) return 1;
  return 0;
}

/* Stubs for aliased functions that are reported as not provided. */
CCTK_INT EnableProlongating(CCTK_INT Status) { (void)Status; return 0; }
CCTK_INT GetRefinementLevel(CCTK_POINTER_TO_CONST cctkGH) { (void)cctkGH; return 0; }
/* MoL asks for a device: when the physics runs on the GPU, it then hands its linear combinations
 * (the Runge-Kutta updates) to LinearCombination below, which does them on the GPU */
CCTK_INT Device_GetDevice(CCTK_POINTER_TO_CONST cctkGH) {
  (void)cctkGH;
  const char *v = getenv("SPECCOSMO_GPU_LINCOMB"); /* =0: MoL's updates on the CPU, for testing */
  if (v && (!strcmp(v, "0") || !strcasecmp(v, "off") || !strcasecmp(v, "no"))) return -1;
  return CCTKi_gpu_physics ? 0 : -1;
}
CCTK_INT Driver_GetValidRegion(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT vi, CCTK_INT tl) { (void)cctkGH; (void)vi; (void)tl; return -1; }
void Driver_SetValidRegion(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT vi, CCTK_INT tl, CCTK_INT wh) { (void)cctkGH; (void)vi; (void)tl; (void)wh; }
CCTK_INT LinearCombination(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT var, CCTK_INT rl, CCTK_INT tl, CCTK_REAL scale,
                           const CCTK_INT *srcs, const CCTK_INT *tls, const CCTK_REAL *facts, CCTK_INT nsrcs) {
  (void)cctkGH; (void)rl;
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics && CCTK_VarTypeI(var) == CCTK_VARIABLE_REAL && nsrcs <= 16) {
    const double *sp[16];
    CCTK_REAL *v = CCTKi_VarPtr(var, tl);
    if (!v) CCTKi_Fatal("LinearCombination: %s has no storage", CCTK_VarName(var));
    for (int n = 0; n < nsrcs; n++) {
      if (CCTK_VarTypeI(srcs[n]) != CCTK_VARIABLE_REAL) CCTKi_Fatal("LinearCombination: wrong type");
      sp[n] = CCTKi_VarPtr(srcs[n], tls[n]);
      if (!sp[n]) CCTKi_Fatal("LinearCombination: %s has no storage", CCTK_VarName(srcs[n]));
    }
    const cctki_group *G = &CCTKi_groups[CCTK_GroupIndexFromVarI(var)];
    if (!scgpu_lincomb(v, scale, sp, facts, (int)nsrcs, G->nelems)) CCTKi_Fatal("LinearCombination on the GPU failed");
    return 0;
  }
#endif
  (void)var; (void)tl; (void)scale; (void)srcs; (void)tls; (void)facts; (void)nsrcs;
  CCTKi_Fatal("LinearCombination is not provided by the standalone driver");
}
CCTK_INT Accelerator_NotifyDataModified(CCTK_POINTER_TO_CONST cctkGH, const CCTK_INT *variables, const CCTK_INT *rls,
                                        const CCTK_INT *tls, CCTK_INT nvariables, CCTK_INT on_device) {
  (void)cctkGH; (void)variables; (void)rls; (void)tls; (void)nvariables; (void)on_device;
  return 0;
}
CCTK_POINTER_TO_CONST GetMPICommWorld(CCTK_POINTER_TO_CONST cctkGH) {
  (void)cctkGH;
  static MPI_Comm comm = MPI_COMM_WORLD;
  return &comm;
}

int CCTK_Barrier(const cGH *GH) { (void)GH; MPI_Barrier(MPI_COMM_WORLD); return 0; }
int CCTK_IsGHComplete(void) { return CCTKi_GH != NULL; }

/* ----------------------------------------------------------- symmetry */
int SetCartSymVI(cGH *GH, int *sym, int vi) { (void)GH; (void)sym; return vi >= 0 ? 0 : -1; }
int SetCartSymVN(cGH *GH, int *sym, const char *vn) {
  int vi = CCTK_VarIndex(vn);
  if (vi < 0) CCTK_VWarn(1, __LINE__, __FILE__, "Runtime", "SetCartSymVN: unknown variable %s", vn);
  return SetCartSymVI(GH, sym, vi);
}
int SetCartSymGI(cGH *GH, int *sym, int gi) { (void)GH; (void)sym; return gi >= 0 ? 0 : -1; }
int SetCartSymGN(cGH *GH, int *sym, const char *gn) { return SetCartSymGI(GH, sym, CCTK_GroupIndex(gn)); }
