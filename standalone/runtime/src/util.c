/* SpecCosmo standalone runtime: Util_Table key/value tables (subset). */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cctki_runtime.h"
#include "util_Table.h"

typedef struct {
  char *key;
  int type;          /* CCTK_VARIABLE_INT, _REAL, _CHAR (string) */
  int n;
  void *data;
} tentry;

typedef struct {
  int used, flags, n, cap;
  tentry *e;
} table_t;

static table_t *tables = NULL;
static int ntables = 0;

static table_t *T(int h) { return (h >= 0 && h < ntables && tables[h].used) ? &tables[h] : NULL; }

int Util_TableCreate(int flags) {
  for (int i = 0; i < ntables; i++)
    if (!tables[i].used) {
      memset(&tables[i], 0, sizeof(table_t));
      tables[i].used = 1;
      tables[i].flags = flags;
      return i;
    }
  tables = realloc(tables, sizeof(table_t) * (size_t)(ntables + 1));
  memset(&tables[ntables], 0, sizeof(table_t));
  tables[ntables].used = 1;
  tables[ntables].flags = flags;
  return ntables++;
}

int Util_TableDestroy(int h) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  for (int i = 0; i < t->n; i++) { free(t->e[i].key); free(t->e[i].data); }
  free(t->e);
  t->used = 0;
  return 0;
}

static tentry *find(table_t *t, const char *key) {
  for (int i = 0; i < t->n; i++)
    if (CCTKi_Strcmpi(t->e[i].key, key) == 0) return &t->e[i];
  return NULL;
}

static int set(int h, const char *key, int type, int n, const void *data, size_t elsize) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  tentry *e = find(t, key);
  int existed = e != NULL;
  if (!e) {
    if (t->n == t->cap) {
      t->cap = t->cap ? 2 * t->cap : 8;
      t->e = realloc(t->e, sizeof(tentry) * (size_t)t->cap);
    }
    e = &t->e[t->n++];
    e->key = CCTKi_Strdup(key);
    e->data = NULL;
  }
  free(e->data);
  e->type = type;
  e->n = n;
  e->data = malloc(elsize * (size_t)(n ? n : 1) + 1);
  memcpy(e->data, data, elsize * (size_t)n);
  if (type == CCTK_VARIABLE_CHAR) ((char *)e->data)[n] = 0;
  return existed;
}

int Util_TableSetInt(int h, CCTK_INT v, const char *key) { return set(h, key, CCTK_VARIABLE_INT, 1, &v, sizeof v); }
int Util_TableSetReal(int h, CCTK_REAL v, const char *key) { return set(h, key, CCTK_VARIABLE_REAL, 1, &v, sizeof v); }
int Util_TableSetString(int h, const char *s, const char *key) { return set(h, key, CCTK_VARIABLE_CHAR, (int)strlen(s), s, 1); }
int Util_TableSetIntArray(int h, int N, const CCTK_INT a[], const char *key) { return set(h, key, CCTK_VARIABLE_INT, N, a, sizeof(CCTK_INT)); }
int Util_TableSetRealArray(int h, int N, const CCTK_REAL a[], const char *key) { return set(h, key, CCTK_VARIABLE_REAL, N, a, sizeof(CCTK_REAL)); }

int Util_TableDeleteKey(int h, const char *key) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  for (int i = 0; i < t->n; i++)
    if (CCTKi_Strcmpi(t->e[i].key, key) == 0) {
      free(t->e[i].key); free(t->e[i].data);
      t->e[i] = t->e[--t->n];
      return 0;
    }
  return UTIL_ERROR_TABLE_NO_SUCH_KEY;
}

int Util_TableQueryValueInfo(int h, CCTK_INT *type_code, CCTK_INT *N, const char *key) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  tentry *e = find(t, key);
  if (!e) return 0;
  if (type_code) *type_code = e->type;
  if (N) *N = e->n;
  return 1;
}

static int get_num(int h, const char *key, int want_real, int N, void *out) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  tentry *e = find(t, key);
  if (!e) return UTIL_ERROR_TABLE_NO_SUCH_KEY;
  if (e->type == CCTK_VARIABLE_CHAR) return UTIL_ERROR_TABLE_WRONG_DATA_TYPE;
  for (int i = 0; i < e->n && i < N; i++) {
    double v = e->type == CCTK_VARIABLE_REAL ? ((CCTK_REAL *)e->data)[i] : (double)((CCTK_INT *)e->data)[i];
    if (want_real) ((CCTK_REAL *)out)[i] = v;
    else ((CCTK_INT *)out)[i] = (CCTK_INT)v;
  }
  return e->n;
}

int Util_TableGetInt(int h, CCTK_INT *v, const char *key) { int r = get_num(h, key, 0, 1, v); return r > 0 ? 1 : r; }
int Util_TableGetReal(int h, CCTK_REAL *v, const char *key) { int r = get_num(h, key, 1, 1, v); return r > 0 ? 1 : r; }
int Util_TableGetIntArray(int h, int N, CCTK_INT a[], const char *key) { return get_num(h, key, 0, N, a); }
int Util_TableGetRealArray(int h, int N, CCTK_REAL a[], const char *key) { return get_num(h, key, 1, N, a); }

int Util_TableGetString(int h, int len, char buf[], const char *key) {
  table_t *t = T(h);
  if (!t) return UTIL_ERROR_BAD_HANDLE;
  tentry *e = find(t, key);
  if (!e) return UTIL_ERROR_TABLE_NO_SUCH_KEY;
  if (e->type != CCTK_VARIABLE_CHAR) return UTIL_ERROR_TABLE_WRONG_DATA_TYPE;
  if (buf && len > 0) snprintf(buf, (size_t)len, "%s", (char *)e->data);
  return e->n;
}

/* "key = value key2 = {1 2 3} key3 = 'string'" */
int Util_TableCreateFromString(const char *s) {
  int h = Util_TableCreate(UTIL_TABLE_FLAGS_CASE_INSENSITIVE);
  const char *p = s;
  while (*p) {
    while (*p && (isspace((unsigned char)*p) || *p == ',')) p++;
    if (!*p) break;
    char key[256];
    int n = 0;
    while (*p && (isalnum((unsigned char)*p) || *p == '_' || *p == ':') && n < 255) key[n++] = *p++;
    key[n] = 0;
    while (isspace((unsigned char)*p)) p++;
    if (*p != '=' || !n) { Util_TableDestroy(h); return UTIL_ERROR_BAD_INPUT; }
    p++;
    while (isspace((unsigned char)*p)) p++;
    if (*p == '{') {
      p++;
      double vals[1024];
      int nv = 0, isreal = 0;
      while (*p && *p != '}') {
        while (isspace((unsigned char)*p) || *p == ',') p++;
        if (*p == '}') break;
        char *end;
        const char *st = p;
        double v = strtod(p, &end);
        if (end == p) { Util_TableDestroy(h); return UTIL_ERROR_BAD_INPUT; }
        for (const char *c = st; c < end; c++) if (*c == '.' || *c == 'e' || *c == 'E') isreal = 1;
        if (nv < 1024) vals[nv++] = v;
        p = end;
      }
      if (*p == '}') p++;
      if (isreal) Util_TableSetRealArray(h, nv, vals, key);
      else {
        CCTK_INT iv[1024];
        for (int i = 0; i < nv; i++) iv[i] = (CCTK_INT)vals[i];
        Util_TableSetIntArray(h, nv, iv, key);
      }
    } else if (*p == '"' || *p == '\'') {
      char q = *p++;
      const char *st = p;
      while (*p && *p != q) p++;
      char *str = malloc((size_t)(p - st) + 1);
      memcpy(str, st, (size_t)(p - st));
      str[p - st] = 0;
      Util_TableSetString(h, str, key);
      free(str);
      if (*p) p++;
    } else {
      char *end;
      const char *st = p;
      double v = strtod(p, &end);
      if (end == p) {
        const char *w = p;
        while (*p && !isspace((unsigned char)*p)) p++;
        char *str = malloc((size_t)(p - w) + 1);
        memcpy(str, w, (size_t)(p - w));
        str[p - w] = 0;
        Util_TableSetString(h, str, key);
        free(str);
        continue;
      }
      int isreal = 0;
      for (const char *c = st; c < end; c++) if (*c == '.' || *c == 'e' || *c == 'E') isreal = 1;
      if (isreal) Util_TableSetReal(h, v, key);
      else Util_TableSetInt(h, (CCTK_INT)v, key);
      p = end;
    }
  }
  return h;
}
