/* SpecCosmo standalone runtime: schedule tree (Cactus schedule.ccl semantics). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <ctype.h>
#include <math.h>
#include <mpi.h>

#include "cctki_runtime.h"

typedef struct sitem {
  int is_group;
  char *name, *alias, *where, *thorn, *lang, *desc;
  int at;
  char **before, **after, **whilev, **ifv, **options;
  int *storage;  /* gid, tl pairs, -1 terminated */
  int *sync;     /* gids, -1 terminated */
  void (*func)(cGH *const);
  int order;
  double time;
  long calls;
} sitem;

typedef struct container {
  char *key;      /* "BIN:EVOL" or "GROUP:mol_poststep" */
  sitem **items;
  int n, cap;
  int sorted;
} container;

static container *conts = NULL;
static int nconts = 0, capconts = 0;
static int item_counter = 0;
static const char *cur_thorn = "?";
static int *storage_req = NULL;  /* per group, -2 = none requested */

/* (gid, timelevels) pairs terminated by a single -1; timelevels may itself be -1 ("all") */
static int *dup_pairs(const int *l) {
  int n = 0;
  while (l && l[n] != -1) n += 2;
  int *r = malloc(sizeof(int) * ((size_t)n + 1));
  for (int i = 0; i < n; i++) r[i] = l[i];
  r[n] = -1;
  return r;
}

static char **dup_list(const char **l) {
  int n = 0;
  while (l && l[n]) n++;
  char **r = calloc((size_t)n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) r[i] = CCTKi_Strdup(l[i]);
  return r;
}

static int *dup_ints(const int *l) {
  int n = 0;
  while (l && l[n] != -1) n++;
  int *r = malloc(sizeof(int) * ((size_t)n + 1));
  for (int i = 0; i < n; i++) r[i] = l[i];
  r[n] = -1;
  return r;
}

static void normalize_bin(const char *where, char *out, size_t n) {
  const char *w = where;
  if (strncasecmp(w, "CCTK_", 5) == 0) w += 5;
  size_t i = 0;
  for (; *w && i + 1 < n; w++) out[i++] = (char)toupper((unsigned char)*w);
  out[i] = 0;
}

static container *get_container(const char *key, int create) {
  for (int i = 0; i < nconts; i++)
    if (CCTKi_Strcmpi(conts[i].key, key) == 0) return &conts[i];
  if (!create) return NULL;
  if (nconts == capconts) {
    capconts = capconts ? 2 * capconts : 64;
    conts = realloc(conts, sizeof(container) * (size_t)capconts);
  }
  container *c = &conts[nconts++];
  memset(c, 0, sizeof *c);
  c->key = CCTKi_Strdup(key);
  return c;
}

static void bin_key(const char *bin, char *key, size_t n) {
  char b[128];
  normalize_bin(bin, b, sizeof b);
  snprintf(key, n, "BIN:%s", b);
}

static void group_key(const char *g, char *key, size_t n) { snprintf(key, n, "GROUP:%s", g); }

void CCTKi_ScheduleSetThorn(const char *thorn, const char *impl) {
  (void)impl;
  cur_thorn = thorn;
}

void CCTKi_ScheduleStorage(int gid, int tl) {
  if (!storage_req) {
    storage_req = malloc(sizeof(int) * (size_t)(CCTKi_ngroups + 1));
    for (int i = 0; i <= CCTKi_ngroups; i++) storage_req[i] = -2;
  }
  int want = tl < 0 ? CCTKi_groups[gid].ntl_declared : tl;
  if (want > storage_req[gid]) storage_req[gid] = want;
}

void CCTKi_ScheduleItem(int is_group, const char *name, const char *alias, int at, const char *where,
                        const char **before, const char **after, const char **whilev, const char **ifv,
                        const char **options, const int *storage, const int *sync, const char *lang,
                        void (*func)(cGH *const), const char *desc) {
  sitem *it = calloc(1, sizeof(sitem));
  it->is_group = is_group;
  it->name = CCTKi_Strdup(name);
  it->alias = CCTKi_Strdup(alias ? alias : name);
  it->at = at;
  it->where = CCTKi_Strdup(where);
  it->thorn = CCTKi_Strdup(cur_thorn);
  it->lang = CCTKi_Strdup(lang ? lang : "");
  it->desc = CCTKi_Strdup(desc ? desc : "");
  it->before = dup_list(before);
  it->after = dup_list(after);
  it->whilev = dup_list(whilev);
  it->ifv = dup_list(ifv);
  it->options = dup_list(options);
  it->storage = dup_pairs(storage);
  it->sync = dup_ints(sync);
  it->func = func;
  it->order = item_counter++;
  char key[256];
  if (at) bin_key(where, key, sizeof key);
  else group_key(where, key, sizeof key);
  container *c = get_container(key, 1);
  if (c->n == c->cap) {
    c->cap = c->cap ? 2 * c->cap : 8;
    c->items = realloc(c->items, sizeof(sitem *) * (size_t)c->cap);
  }
  c->items[c->n++] = it;
}

static int in_list(char **l, const char *s) {
  for (int i = 0; l && l[i]; i++)
    if (CCTKi_Strcmpi(l[i], s) == 0) return 1;
  return 0;
}

/* a must come before b ? */
static int must_precede(sitem *a, sitem *b) {
  return in_list(a->before, b->alias) || in_list(a->before, b->name) || in_list(b->after, a->alias) ||
         in_list(b->after, a->name);
}

static void sort_container(container *c) {
  int n = c->n;
  sitem **out = malloc(sizeof(sitem *) * (size_t)(n ? n : 1));
  char *placed = calloc((size_t)n + 1, 1);
  for (int k = 0; k < n; k++) {
    int pick = -1;
    for (int i = 0; i < n && pick < 0; i++) {
      if (placed[i]) continue;
      int ok = 1;
      for (int j = 0; j < n && ok; j++)
        if (j != i && !placed[j] && must_precede(c->items[j], c->items[i])) ok = 0;
      if (ok) pick = i;
    }
    if (pick < 0) {
      fprintf(stderr, "speccosmo: schedule ordering cycle in %s among:", c->key);
      for (int i = 0; i < n; i++) if (!placed[i]) fprintf(stderr, " %s", c->items[i]->alias);
      fprintf(stderr, "\n");
      CCTKi_Fatal("inconsistent BEFORE/AFTER constraints");
    }
    placed[pick] = 1;
    out[k] = c->items[pick];
  }
  memcpy(c->items, out, sizeof(sitem *) * (size_t)n);
  free(out);
  free(placed);
  c->sorted = 1;
}

void CCTKi_ScheduleFinalize(void) {
  /* items keep creation order (thorn order, then declaration order) as tie-breaker */
  for (int i = 0; i < nconts; i++) sort_container(&conts[i]);
  /* storage: explicit STORAGE statements, plus all ordinary groups
   * (equivalent to Carpet::enable_all_storage = yes, which all SpecCosmo parameter files use) */
  for (int g = 0; g < CCTKi_ngroups; g++) {
    int want = storage_req ? storage_req[g] : -2;
    if (want == -2) want = CCTKi_groups[g].ntl_declared <= 3 ? CCTKi_groups[g].ntl_declared : 0;
    CCTKi_SetGroupStorage(g, want);
  }
}

/* ----------------------------------------------------------- traversal */
static int var_true(const char *name) {
  int vi = CCTK_VarIndex(name);
  if (vi < 0) CCTKi_Fatal("schedule: unknown WHILE/IF variable %s", name);
  void *p = CCTKi_VarPtr(vi, 0);
  if (!p) CCTKi_Fatal("schedule: WHILE/IF variable %s has no storage", name);
  if (CCTK_VarTypeI(vi) == CCTK_VARIABLE_INT) return *(CCTK_INT *)p != 0;
  return *(CCTK_REAL *)p != 0.0;
}

static void traverse_container(container *c, cGH *GH);

/* SPECCOSMO_NANCHECK=1: after every scheduled routine, look for NaN/Inf in every real variable with
 * storage and report each variable the first time it turns non-finite, naming the routine that did it.
 * A debugging aid: it scans all of memory after every routine, so it is slow. */
static unsigned char *nan_seen = NULL;

static void nan_check(const sitem *it, cGH *GH) {
  if (!nan_seen) nan_seen = calloc((size_t)CCTKi_nvars + 1, 1);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  for (int vi = 0; vi < CCTKi_nvars; vi++) {
    if (nan_seen[vi]) continue;
    const cctki_group *G = &CCTKi_groups[CCTKi_vars[vi].gid];
    if (G->vartype != CCTK_VARIABLE_REAL || G->ntl_active < 1) continue;
    const CCTK_REAL *d = (const CCTK_REAL *)CCTKi_VarPtr(vi, 0);
    if (!d) continue;
    size_t n = G->nelems, bad = 0, first = 0;
    for (size_t i = 0; i < n; i++)
      if (!isfinite(d[i])) { if (!bad) first = i; bad++; }
    if (bad) {
      nan_seen[vi] = 1;
      fprintf(stderr, "[nancheck rank %d it=%d] %s became non-finite (%zu of %zu points, first at %zu = %g) after %s::%s in %s\n",
              rank, GH->cctk_iteration, CCTKi_vars[vi].fullname, bad, n, first, d[first], it->thorn, it->name, it->where);
      fflush(stderr);
    }
  }
}

static void run_item(sitem *it, cGH *GH) {
  if (it->is_group) {
    char key[256];
    group_key(it->name, key, sizeof key);
    container *c = get_container(key, 0);
    if (c) traverse_container(c, GH);
    return;
  }
  for (int i = 0; it->storage[i] != -1; i += 2) {
    int g = it->storage[i], tl = it->storage[i + 1];
    int want = tl < 0 ? CCTKi_groups[g].ntl_declared : tl;
    if (CCTKi_groups[g].ntl_active < want) CCTKi_SetGroupStorage(g, want);
  }
  static int trace = -1;
  if (trace < 0) trace = getenv("SPECCOSMO_TRACE") != NULL;
  if (trace) {
    fprintf(stderr, "[trace it=%d] %s::%s (in %s)\n", GH->cctk_iteration, it->thorn, it->name, it->where);
    fflush(stderr);
  }
  double t0 = CCTKi_WallTime();
  if (it->func) it->func(GH);
  if (trace) {
    fprintf(stderr, "[trace] done %s::%s\n", it->thorn, it->name);
    fflush(stderr);
  }
  int nsync = 0;
  while (it->sync[nsync] != -1) nsync++;
  if (nsync) CCTKi_SyncGroups(GH, nsync, it->sync);
  it->time += CCTKi_WallTime() - t0;
  it->calls++;
  static int nancheck = -1;
  if (nancheck < 0) nancheck = getenv("SPECCOSMO_NANCHECK") && strcmp(getenv("SPECCOSMO_NANCHECK"), "0");
  if (nancheck && it->func) nan_check(it, GH);
}

static void traverse_container(container *c, cGH *GH) {
  for (int i = 0; i < c->n; i++) {
    sitem *it = c->items[i];
    int ok = 1;
    for (int k = 0; it->ifv[k]; k++)
      if (!var_true(it->ifv[k])) ok = 0;
    if (!ok) continue;
    if (it->whilev[0]) {
      for (;;) {
        int go = 1;
        for (int k = 0; it->whilev[k]; k++)
          if (!var_true(it->whilev[k])) go = 0;
        if (!go) break;
        run_item(it, GH);
      }
    } else {
      run_item(it, GH);
    }
  }
}

/* Run every scheduled (non-group) routine called `name`, wherever it is scheduled.
   Returns the number of routines run. */
int CCTKi_ScheduleRunRoutine(const char *name, cGH *GH) {
  int n = 0;
  for (int c = 0; c < nconts; c++)
    for (int i = 0; i < conts[c].n; i++) {
      sitem *it = conts[c].items[i];
      if (!it->is_group && strcasecmp(it->name, name) == 0) {
        run_item(it, GH);
        n++;
      }
    }
  return n;
}

void CCTKi_ScheduleTraverse(const char *bin, cGH *GH) {
  char key[256];
  bin_key(bin, key, sizeof key);
  container *c = get_container(key, 0);
  if (c) traverse_container(c, GH);
}

/* -------------------------------------------------------------- printing */
static void print_container(container *c, int depth, int maxdepth) {
  if (depth > maxdepth) return;
  for (int i = 0; i < c->n; i++) {
    sitem *it = c->items[i];
    printf("%*s", 2 * depth + 2, "");
    if (it->whilev[0]) printf("while (%s) ", it->whilev[0]);
    if (it->ifv[0]) printf("if (%s) ", it->ifv[0]);
    if (it->is_group) {
      printf("GROUP %s%s%s: %s\n", it->name, strcmp(it->name, it->alias) ? " AS " : "",
             strcmp(it->name, it->alias) ? it->alias : "", it->desc);
      char key[256];
      group_key(it->name, key, sizeof key);
      container *g = get_container(key, 0);
      if (g) print_container(g, depth + 1, maxdepth);
    } else {
      printf("%s::%s: %s\n", it->thorn, it->name, it->desc);
    }
  }
}

void CCTKi_SchedulePrint(void) {
  static const char *bins[] = {"STARTUP", "WRAGH", "PARAMCHECK", "BASEGRID", "POSTREGRIDINITIAL", "INITIAL",
                               "POSTRESTRICTINITIAL", "POSTINITIAL", "POSTPOSTINITIAL", "RECOVER_VARIABLES",
                               "POST_RECOVER_VARIABLES", "CPINITIAL", "PRESTEP", "EVOL", "POSTSTEP",
                               "CHECKPOINT", "ANALYSIS", "TERMINATE", "SHUTDOWN", NULL};
  printf("--------------------------------------------------------------------------------\n");
  printf("Schedule tree:\n");
  for (int b = 0; bins[b]; b++) {
    char key[256];
    bin_key(bins[b], key, sizeof key);
    container *c = get_container(key, 0);
    if (!c || !c->n) continue;
    printf("  [CCTK_%s]\n", bins[b]);
    print_container(c, 1, 12);
  }
  printf("--------------------------------------------------------------------------------\n");
  fflush(stdout);
}

typedef struct { const char *thorn, *name, *where; double t; long calls; } trow;
static int trow_cmp(const void *a, const void *b) {
  double x = ((const trow *)a)->t, y = ((const trow *)b)->t;
  return (x < y) - (x > y);
}

void CCTKi_TimersReport(void) {
  int n = 0;
  for (int i = 0; i < nconts; i++) n += conts[i].n;
  trow *rows = calloc((size_t)n + 1, sizeof(trow));
  int m = 0;
  double total = 0;
  for (int i = 0; i < nconts; i++)
    for (int k = 0; k < conts[i].n; k++) {
      sitem *it = conts[i].items[k];
      if (it->is_group || !it->calls) continue;
      rows[m].thorn = it->thorn;
      rows[m].name = it->name;
      rows[m].where = conts[i].key;
      rows[m].t = it->time;
      rows[m].calls = it->calls;
      total += it->time;
      m++;
    }
  qsort(rows, (size_t)m, sizeof(trow), trow_cmp);
  printf("================================================================================\n");
  printf("Timer report (wall-clock seconds, rank 0)\n");
  printf("%-14s %-28s %-24s %10s %12s %6s\n", "Thorn", "Routine", "Scheduled in", "Calls", "Seconds", "%");
  for (int i = 0; i < m; i++)
    printf("%-14.14s %-28.28s %-24.24s %10ld %12.3f %6.1f\n", rows[i].thorn, rows[i].name, rows[i].where,
           rows[i].calls, rows[i].t, total > 0 ? 100.0 * rows[i].t / total : 0.0);
  printf("================================================================================\n");
  free(rows);
}
