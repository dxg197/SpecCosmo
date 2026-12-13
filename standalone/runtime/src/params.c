/* SpecCosmo standalone runtime: parameter handling.
 * Reads Cactus-format parameter files ("thorn::name = value"), validates
 * against the ranges declared in param.ccl, and supports runtime steering
 * (CCTK_ParameterSet) as used by MHD_Analysis/transition.c. */
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <regex.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>

#include "cctki_runtime.h"

static int nparams = 0;
static unsigned char *was_set = NULL, *was_steered = NULL;
static char *parfile_name = NULL;
static char *parfile_contents = NULL;

/* Thorns that may appear in legacy parameter files but have no counterpart
 * (or no effect) in the standalone driver. Their parameters are ignored with a note. */
static const char *ignorable_thorns[] = {
    "SystemStatistics", "CoordBase", "InitBase", "SymBase", "LocalInterp", "LocalInterp2", "CarpetInterp",
    "CarpetInterp2", "CarpetSlab", "CarpetReduce", "Vectors", "TimerReport", "Timers", "HDF5", "zlib", "MPI",
    "LoopControl", "CarpetMask", "TerminationTrigger", "Formaline", "Nice", "SpaceMask", "Dissipation",
    "CarpetIOBasic_old", NULL};

static int count_params(void) {
  int n = 0;
  while (CCTKi_param_table[n].name) n++;
  return n;
}

static int pindex(const cctki_param_desc *p) { return (int)(p - CCTKi_param_table); }

const char *CCTKi_ParFileName(void) { return parfile_name ? parfile_name : ""; }
char *CCTKi_ParFileContents(void) { return parfile_contents; }
int CCTKi_ParamWasSteered(const cctki_param_desc *p) { return was_steered && was_steered[pindex(p)]; }
int CCTKi_ParamWasSet(const cctki_param_desc *p) { return was_set && was_set[pindex(p)]; }

/* thorn may be a thorn or implementation name (case-insensitive). Thorn
 * aliases: "IO" == IOUtil, "driver" == Carpet, "grid" == CartGrid3D, ... via impl. */
const cctki_param_desc *CCTKi_ParamFind(const char *thorn, const char *name) {
  const cctki_param_desc *impl_match = NULL;
  for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
    if (CCTKi_Strcmpi(p->name, name) != 0) continue;
    if (thorn == NULL || CCTKi_Strcmpi(p->thorn, thorn) == 0) return p;
    if (CCTKi_Strcmpi(p->impl, thorn) == 0 && !impl_match) impl_match = p;
  }
  return impl_match;
}

static int thorn_known(const char *thorn) {
  for (const cctki_thorn_desc *t = CCTKi_thorn_table; t->thorn; t++)
    if (CCTKi_Strcmpi(t->thorn, thorn) == 0 || CCTKi_Strcmpi(t->impl, thorn) == 0) return 1;
  return 0;
}

static int thorn_ignorable(const char *thorn) {
  for (int i = 0; ignorable_thorns[i]; i++)
    if (CCTKi_Strcmpi(ignorable_thorns[i], thorn) == 0) return 1;
  return 0;
}

/* ------------------------------------------------------------ ranges */
static int parse_bound(const char *s, double *v) {
  while (isspace((unsigned char)*s)) s++;
  if (*s == '*' || *s == 0) return 0; /* unbounded */
  char *end;
  *v = strtod(s, &end);
  return 1;
}

/* range syntax: [ "(" | "[" ] lo ":" hi [ ")" | "]" ] [ ":" step ] ; lo/hi may be '*' or empty */
static int in_numeric_range(const char *range, double val) {
  char buf[256];
  snprintf(buf, sizeof buf, "%s", range);
  char *s = buf;
  while (isspace((unsigned char)*s)) s++;
  int lo_open = 0, hi_open = 0;
  if (*s == '(') { lo_open = 1; s++; } else if (*s == '[') s++;
  char *colon = strchr(s, ':');
  if (!colon) { /* single value */
    double v;
    if (!parse_bound(s, &v)) return 1;
    return val == v;
  }
  *colon = 0;
  char *hi = colon + 1;
  char *colon2 = strchr(hi, ':');
  if (colon2) *colon2 = 0;
  size_t l = strlen(hi);
  while (l && isspace((unsigned char)hi[l - 1])) hi[--l] = 0;
  if (l && hi[l - 1] == ')') { hi_open = 1; hi[--l] = 0; } else if (l && hi[l - 1] == ']') hi[--l] = 0;
  double lo, up;
  if (parse_bound(s, &lo) && (lo_open ? !(val > lo) : !(val >= lo))) return 0;
  if (parse_bound(hi, &up) && (hi_open ? !(val < up) : !(val <= up))) return 0;
  return 1;
}

static int bool_value(const char *v, int *out) {
  static const char *t[] = {"yes", "y", "true", "t", "1", NULL}, *f[] = {"no", "n", "false", "f", "0", NULL};
  for (int i = 0; t[i]; i++) if (CCTKi_Strcmpi(v, t[i]) == 0) { *out = 1; return 1; }
  for (int i = 0; f[i]; i++) if (CCTKi_Strcmpi(v, f[i]) == 0) { *out = 0; return 1; }
  return 0;
}

static int set_value(const cctki_param_desc *p, const char *value, char *err, size_t errlen, int check_range) {
  const char **r = p->ranges;
  switch (p->type) {
    case CCTKI_PT_REAL: {
      char *end;
      errno = 0;
      /* Fortran-style exponents 1.0d-3 are accepted as in Cactus */
      char buf[128];
      snprintf(buf, sizeof buf, "%s", value);
      for (char *c = buf; *c; c++) if (*c == 'd' || *c == 'D') *c = 'e';
      double v = strtod(buf, &end);
      while (isspace((unsigned char)*end)) end++;
      if (end == buf || *end) { snprintf(err, errlen, "'%s' is not a real number", value); return 0; }
      if (check_range && r && r[0]) {
        int ok = 0;
        for (int i = 0; r[i]; i += 2) if (in_numeric_range(r[i], v)) { ok = 1; break; }
        if (!ok) { snprintf(err, errlen, "value %s is outside the allowed range", value); return 0; }
      }
      *(CCTK_REAL *)p->ptr = v;
      return 1;
    }
    case CCTKI_PT_INT: {
      char *end;
      long v = strtol(value, &end, 10);
      while (isspace((unsigned char)*end)) end++;
      if (end == value || *end) {
        /* accept integral reals like 4.0 */
        double d = strtod(value, &end);
        while (isspace((unsigned char)*end)) end++;
        if (*end || d != floor(d)) { snprintf(err, errlen, "'%s' is not an integer", value); return 0; }
        v = (long)d;
      }
      if (check_range && r && r[0] && !p->accumulator[0]) {
        int ok = 0;
        for (int i = 0; r[i]; i += 2) if (in_numeric_range(r[i], (double)v)) { ok = 1; break; }
        if (!ok) { snprintf(err, errlen, "value %s is outside the allowed range", value); return 0; }
      }
      *(CCTK_INT *)p->ptr = (CCTK_INT)v;
      return 1;
    }
    case CCTKI_PT_BOOLEAN: {
      int b;
      if (!bool_value(value, &b)) { snprintf(err, errlen, "'%s' is not a boolean (yes/no)", value); return 0; }
      *(CCTK_INT *)p->ptr = b;
      return 1;
    }
    case CCTKI_PT_KEYWORD: {
      const char *canon = NULL;
      for (int i = 0; r && r[i]; i += 2) if (CCTKi_Strcmpi(r[i], value) == 0) { canon = r[i]; break; }
      if (!canon) {
        if (check_range) {
          int n = snprintf(err, errlen, "'%s' is not an allowed keyword; choose one of:", value);
          for (int i = 0; r && r[i] && (size_t)n < errlen; i += 2) n += snprintf(err + n, errlen - (size_t)n, " \"%s\"", r[i]);
          return 0;
        }
        canon = value;
      }
      *(const char **)p->ptr = CCTKi_Strdup(value);
      return 1;
    }
    case CCTKI_PT_STRING: {
      if (check_range && r && r[0]) {
        int ok = 0;
        for (int i = 0; r[i]; i += 2) {
          regex_t re;
          if (regcomp(&re, r[i], REG_EXTENDED | REG_NOSUB) != 0) { ok = 1; break; }
          if (regexec(&re, value, 0, NULL, 0) == 0) ok = 1;
          regfree(&re);
          if (ok) break;
        }
        if (!ok) { snprintf(err, errlen, "'%s' does not match the allowed pattern", value); return 0; }
      }
      *(const char **)p->ptr = CCTKi_Strdup(value);
      return 1;
    }
  }
  snprintf(err, errlen, "unknown parameter type");
  return 0;
}

void CCTKi_ParamsSetDefaults(void) {
  nparams = count_params();
  was_set = calloc((size_t)nparams + 1, 1);
  was_steered = calloc((size_t)nparams + 1, 1);
  for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
    char err[512];
    if (!set_value(p, p->defval, err, sizeof err, 0))
      CCTKi_Fatal("bad default for %s::%s: %s", p->thorn, p->name, err);
  }
}

int CCTKi_ParamsSetFromString(const char *thorn, const char *name, const char *value, int is_steer) {
  const cctki_param_desc *p = CCTKi_ParamFind(thorn, name);
  if (!p) return -1;
  char err[1024];
  if (!set_value(p, value, err, sizeof err, 1)) {
    fprintf(stderr, "speccosmo: parameter %s::%s: %s\n", thorn, name, err);
    return -2;
  }
  was_set[pindex(p)] = 1;
  if (is_steer) was_steered[pindex(p)] = 1;
  return 0;
}

char *CCTKi_ParamValueString(const cctki_param_desc *p) {
  char buf[256];
  switch (p->type) {
    case CCTKI_PT_REAL: snprintf(buf, sizeof buf, "%.17g", *(CCTK_REAL *)p->ptr); return CCTKi_Strdup(buf);
    case CCTKI_PT_INT: snprintf(buf, sizeof buf, "%d", *(CCTK_INT *)p->ptr); return CCTKi_Strdup(buf);
    case CCTKI_PT_BOOLEAN: return CCTKi_Strdup(*(CCTK_INT *)p->ptr ? "yes" : "no");
    default: return CCTKi_Strdup(*(const char **)p->ptr ? *(const char **)p->ptr : "");
  }
}

/* ----------------------------------------------------------- parfile */
static char *read_file(const char *fn) {
  FILE *f = fopen(fn, "rb");
  if (!f) return NULL;
  fseek(f, 0, SEEK_END);
  long n = ftell(f);
  fseek(f, 0, SEEK_SET);
  char *s = malloc((size_t)n + 1);
  if (fread(s, 1, (size_t)n, f) != (size_t)n) { fclose(f); free(s); return NULL; }
  s[n] = 0;
  fclose(f);
  return s;
}

int CCTKi_ParamsReadFile(const char *filename) {
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  /* rank 0 reads, broadcasts contents */
  long len = 0;
  char *text = NULL;
  if (rank == 0) {
    text = read_file(filename);
    len = text ? (long)strlen(text) : -1;
  }
  MPI_Bcast(&len, 1, MPI_LONG, 0, MPI_COMM_WORLD);
  if (len < 0) CCTKi_Fatal("cannot read parameter file '%s'", filename);
  if (rank != 0) text = malloc((size_t)len + 1);
  MPI_Bcast(text, (int)len + 1, MPI_CHAR, 0, MPI_COMM_WORLD);
  parfile_name = CCTKi_Strdup(filename);
  parfile_contents = CCTKi_Strdup(text);

  int errors = 0, lineno = 1;
  char *s = text;
  while (*s) {
    /* skip whitespace and comments */
    while (*s && isspace((unsigned char)*s)) { if (*s == '\n') lineno++; s++; }
    if (!*s) break;
    if (*s == '#' || *s == '!') { while (*s && *s != '\n') s++; continue; }
    /* left-hand side */
    char lhs[256];
    int n = 0;
    while (*s && *s != '=' && *s != '\n' && n < 255) lhs[n++] = *s++;
    lhs[n] = 0;
    while (n && isspace((unsigned char)lhs[n - 1])) lhs[--n] = 0;
    if (*s != '=') {
      if (rank == 0) fprintf(stderr, "speccosmo: %s:%d: cannot parse line '%s'\n", filename, lineno, lhs);
      errors++;
      while (*s && *s != '\n') s++;
      continue;
    }
    s++;
    while (*s == ' ' || *s == '\t') s++;
    /* right-hand side: quoted (possibly multi-line) or bare token(s) up to comment/EOL */
    char *val;
    if (*s == '"') {
      s++;
      char *start = s;
      while (*s && *s != '"') { if (*s == '\n') lineno++; s++; }
      size_t L = (size_t)(s - start);
      val = malloc(L + 1);
      memcpy(val, start, L);
      val[L] = 0;
      if (*s == '"') s++;
      /* collapse newlines/continuations inside quoted strings to spaces */
      for (char *c = val; *c; c++) if (*c == '\n' || *c == '\r' || *c == '\\') *c = ' ';
      while (*s && *s != '\n') s++;
    } else {
      char *start = s;
      while (*s && *s != '\n' && *s != '#') s++;
      size_t L = (size_t)(s - start);
      val = malloc(L + 1);
      memcpy(val, start, L);
      val[L] = 0;
      while (L && isspace((unsigned char)val[L - 1])) val[--L] = 0;
      while (*s && *s != '\n') s++;
    }
    if (CCTKi_Strcmpi(lhs, "ActiveThorns") == 0) { free(val); continue; }
    char *sep = strstr(lhs, "::");
    if (!sep) {
      if (rank == 0) fprintf(stderr, "speccosmo: %s:%d: '%s' is not of the form thorn::parameter\n", filename, lineno, lhs);
      errors++;
      free(val);
      continue;
    }
    *sep = 0;
    char *thorn = lhs, *name = sep + 2;
    while (*name == ' ') name++;
    size_t tl = strlen(thorn);
    while (tl && isspace((unsigned char)thorn[tl - 1])) thorn[--tl] = 0;
    int r = CCTKi_ParamsSetFromString(thorn, name, val, 0);
    if (r == -1) {
      if (!thorn_known(thorn) && thorn_ignorable(thorn)) {
        if (rank == 0) printf("Note: parameter %s::%s ignored (thorn %s is not needed by the standalone build)\n", thorn, name, thorn);
      } else if (!thorn_known(thorn)) {
        if (rank == 0) fprintf(stderr, "speccosmo: %s:%d: unknown thorn '%s' (parameter %s)\n", filename, lineno, thorn, name);
        errors++;
      } else {
        if (getenv("SPECCOSMO_STRICT_PARAMS")) {
          if (rank == 0) fprintf(stderr, "speccosmo: %s:%d: unknown parameter %s::%s\n", filename, lineno, thorn, name);
          errors++;
        } else if (rank == 0) {
          fprintf(stderr, "speccosmo: warning: %s:%d: unknown parameter %s::%s (ignored; it does not exist in this version of the code)\n",
                  filename, lineno, thorn, name);
        }
      }
    } else if (r < 0) {
      if (rank == 0) fprintf(stderr, "speccosmo: (at %s:%d)\n", filename, lineno);
      errors++;
    }
    free(val);
  }
  free(text);
  return errors;
}

/* Accumulator parameters (e.g. MoL::MoL_Num_Evolved_Vars) */
void CCTKi_ParamsFinalize(void) {
  for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
    if (!p->accumulator[0]) continue;
    if (p->type != CCTKI_PT_INT && p->type != CCTKI_PT_REAL) continue;
    double sum = p->type == CCTKI_PT_INT ? *(CCTK_INT *)p->ptr : *(CCTK_REAL *)p->ptr;
    for (const cctki_param_desc *q = CCTKi_param_table; q->name; q++) {
      if (!q->accumulator_base[0]) continue;
      const char *sep = strstr(q->accumulator_base, "::");
      if (!sep) continue;
      char th[128];
      snprintf(th, sizeof th, "%.*s", (int)(sep - q->accumulator_base), q->accumulator_base);
      if (CCTKi_Strcmpi(sep + 2, p->name) != 0) continue;
      if (CCTKi_Strcmpi(th, p->impl) != 0 && CCTKi_Strcmpi(th, p->thorn) != 0) continue;
      sum += q->type == CCTKI_PT_INT ? *(CCTK_INT *)q->ptr : *(CCTK_REAL *)q->ptr;
    }
    if (p->type == CCTKI_PT_INT) *(CCTK_INT *)p->ptr = (CCTK_INT)sum;
    else *(CCTK_REAL *)p->ptr = sum;
  }
}

void CCTKi_ParamsWrite(const char *filename) {
  FILE *f = fopen(filename, "w");
  if (!f) return;
  fprintf(f, "# Effective parameters written by SpecCosmo (all parameters, including defaults)\n");
  const char *last = "";
  for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
    if (strcmp(last, p->thorn) != 0) { fprintf(f, "\n# ---- %s\n", p->thorn); last = p->thorn; }
    char *v = CCTKi_ParamValueString(p);
    if (p->type == CCTKI_PT_KEYWORD || p->type == CCTKI_PT_STRING || p->type == CCTKI_PT_BOOLEAN)
      fprintf(f, "%s::%s = \"%s\"\n", p->thorn, p->name, v);
    else
      fprintf(f, "%s::%s = %s\n", p->thorn, p->name, v);
    free(v);
  }
  fclose(f);
}

/* ------------------------------------------------------------ flesh API */
int CCTK_ParameterSet(const char *name, const char *thorn, const char *value) {
  int r = CCTKi_ParamsSetFromString(thorn, name, value, 1);
  if (r == -1) {
    CCTK_VWarn(1, __LINE__, __FILE__, "Runtime", "CCTK_ParameterSet: unknown parameter %s::%s", thorn, name);
    return -1;
  }
  if (r < 0) return -2;
  return 0;
}

const void *CCTK_ParameterGet(const char *name, const char *thorn, int *type) {
  const cctki_param_desc *p = CCTKi_ParamFind(thorn, name);
  if (!p) return NULL;
  if (type) {
    switch (p->type) {
      case CCTKI_PT_REAL: *type = 2; break;    /* PARAMETER_REAL */
      case CCTKI_PT_INT: *type = 3; break;     /* PARAMETER_INT */
      case CCTKI_PT_BOOLEAN: *type = 4; break; /* PARAMETER_BOOLEAN */
      case CCTKI_PT_KEYWORD: *type = 0; break; /* PARAMETER_KEYWORD */
      default: *type = 1;                      /* PARAMETER_STRING */
    }
  }
  return p->ptr;
}

char *CCTK_ParameterValString(const char *name, const char *thorn) {
  const cctki_param_desc *p = CCTKi_ParamFind(thorn, name);
  return p ? CCTKi_ParamValueString(p) : NULL;
}

int CCTK_ParameterFilename(int len, char *filename) {
  snprintf(filename, (size_t)len, "%s", CCTKi_ParFileName());
  return (int)strlen(filename);
}
