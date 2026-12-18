/* SpecCosmo standalone runtime: output and checkpointing.
 *
 *  ASCII formats are byte-compatible with CarpetIOScalar / CarpetIOASCII so
 *  that existing analysis scripts (and comparisons with old Cactus runs) work.
 *  HDF5 output follows the CarpetIOHDF5 dataset layout ("IMPL::var it=N tl=0 rl=0")
 *  and is accompanied by an XDMF index for ParaView / VisIt.
 *  Checkpoints store global arrays, so a run can be restarted on a different
 *  number of MPI processes.
 */
#include <ctype.h>
#include <dirent.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pwd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <mpi.h>
#include <hdf5.h>

#include "cctki_runtime.h"
#include "cctki_params.h"
#include "CoordBase.h"
#include "util_Table.h"
#include "speccosmo_spectrum.h"

#define P_IO cctki_par_ioutil_
#define P_BASIC cctki_par_iobasic_
#define P_SCALAR cctki_par_carpetioscalar_
#define P_ASCII cctki_par_carpetioascii_
#define P_HDF5 cctki_par_carpetiohdf5_
#define P_SPEC cctki_par_iospectrum_

static char out_dir[PATH_MAX] = ".";
static char cp_dir[PATH_MAX] = ".";
static char rec_dir[PATH_MAX] = ".";
static int rank = 0, nprocs = 1;
static int recovering = 0;
static char created_line[512];

const char *CCTKi_OutDir(void) { return out_dir; }
static void cosmic_clock(const cGH *GH, double *a, double *age);

/* ------------------------------------------------------------- helpers */
static void expand_parfile(const char *in, char *out, size_t n) {
  const char *pf = CCTKi_ParFileName();
  const char *base = strrchr(pf, '/');
  base = base ? base + 1 : pf;
  char stem[PATH_MAX];
  snprintf(stem, sizeof stem, "%s", base);
  char *dot = strrchr(stem, '.');
  if (dot && !strcmp(dot, ".par")) *dot = 0;
  const char *p = strstr(in, "$parfile");
  if (p) snprintf(out, n, "%.*s%s%s", (int)(p - in), in, stem, p + 8);
  else snprintf(out, n, "%s", in);
}

static void mkdir_p(const char *path) {
  char tmp[PATH_MAX];
  snprintf(tmp, sizeof tmp, "%s", path);
  for (char *p = tmp + 1; *p; p++)
    if (*p == '/') { *p = 0; mkdir(tmp, 0755); *p = '/'; }
  mkdir(tmp, 0755);
}

static int every_or_default(int every) { return every == -1 ? P_IO.out_every : every; }
static int due(const cGH *GH, int every) {
  every = every_or_default(every);
  return every > 0 && GH->cctk_iteration % every == 0;
}

static int prec(void) { return P_IO.out_precision > 0 ? P_IO.out_precision : 15; }

/* track which files were already written during this run */
typedef struct { char *name; } fentry;
static fentry *files = NULL;
static int nfiles = 0, capfiles = 0;

/* open for appending; on first use in this run truncate (unless recovering) and return *isnew=1 */
static FILE *open_out(const char *path, int *isnew) {
  for (int i = 0; i < nfiles; i++)
    if (!strcmp(files[i].name, path)) { *isnew = 0; return fopen(path, "a"); }
  if (nfiles == capfiles) { capfiles = capfiles ? 2 * capfiles : 256; files = realloc(files, sizeof(fentry) * capfiles); }
  files[nfiles++].name = CCTKi_Strdup(path);
  if (recovering && access(path, F_OK) == 0) { *isnew = 0; return fopen(path, "a"); }
  *isnew = 1;
  return fopen(path, "w");
}

static const char *short_name(int vi) { return CCTKi_vars[vi].name; }

/* variable name used in file names: Cactus replaces [ and ] */
static void file_var_name(int vi, char *buf, size_t n) {
  snprintf(buf, n, "%s", short_name(vi));
  for (char *c = buf; *c; c++) if (*c == '[' || *c == ']') *c = '_';
}

/* -------------------------------------------------------------- init */
void CCTKi_IOInit(cGH *GH) {
  static int done = 0;
  (void)GH;
  if (done) return;
  done = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  expand_parfile(P_IO.out_dir, out_dir, sizeof out_dir);
  expand_parfile(P_IO.checkpoint_dir, cp_dir, sizeof cp_dir);
  expand_parfile(P_IO.recover_dir, rec_dir, sizeof rec_dir);
  if (rank == 0) {
    mkdir_p(out_dir);
    char fn[PATH_MAX + 64];
    const char *pf = CCTKi_ParFileName();
    const char *base = strrchr(pf, '/');
    base = base ? base + 1 : pf;
    snprintf(fn, sizeof fn, "%s/%s", out_dir, base);
    char *txt = CCTKi_ParFileContents();
    char rp1[PATH_MAX], rp2[PATH_MAX];
    int same = realpath(pf, rp1) && realpath(fn, rp2) && !strcmp(rp1, rp2);
    if (txt && !same) {
      FILE *f = fopen(fn, "w");
      if (f) { fputs(txt, f); fclose(f); }
    }
    snprintf(fn, sizeof fn, "%s/parameters-effective.par", out_dir);
    CCTKi_ParamsWrite(fn);
  }
  char host[256] = "";
  gethostname(host, sizeof host);
  struct passwd *pw = getpwuid(getuid());
  time_t now = time(NULL);
  char date[128];
  strftime(date, sizeof date, "%b %d %Y at %H:%M:%S%z", localtime(&now));
  snprintf(created_line, sizeof created_line, "# created on %s by %s on %s\n", host, pw ? pw->pw_name : "?", date);
  MPI_Barrier(MPI_COMM_WORLD);
}

/* --------------------------------------------------- data extraction */
/* Values of variable vi (tl 0) at the given global points; result valid on rank 0. */
static void extract_points(const cGH *GH, int vi, int n, const int *gi, const int *gj, const int *gk, double *out) {
  double *loc = calloc((size_t)n + 1, sizeof(double));
  CCTK_REAL *d = CCTKi_VarPtr(vi, 0);
  int lo[3], hi[3];
  CCTKi_OwnedRange(GH, lo, hi);
  if (d)
    for (int p = 0; p < n; p++) {
      int i = gi[p] - GH->cctk_lbnd[0], j = gj[p] - GH->cctk_lbnd[1], k = gk[p] - GH->cctk_lbnd[2];
      if (i >= lo[0] && i < hi[0] && j >= lo[1] && j < hi[1] && k >= lo[2] && k < hi[2])
        loc[p] = d[CCTK_GFINDEX3D(GH, i, j, k)];
    }
  MPI_Reduce(loc, out, n, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  free(loc);
}

void CCTKi_GatherGF(const cGH *GH, int vi, int tl, double *global) {
  CCTK_REAL *d = CCTKi_VarPtr(vi, tl);
  int lo[3], hi[3];
  CCTKi_OwnedRange(GH, lo, hi);
  size_t plane = (size_t)GH->cctk_lsh[0] * GH->cctk_lsh[1];
  int nz = hi[2] - lo[2];
  int cnt = (int)(plane * nz);
  int *cnts = NULL, *displ = NULL;
  if (rank == 0) { cnts = malloc(sizeof(int) * nprocs); displ = malloc(sizeof(int) * nprocs); }
  int z0 = GH->cctk_lbnd[2] + lo[2];
  int info[2] = {cnt, (int)(plane * z0)};
  int *allinfo = rank == 0 ? malloc(sizeof(int) * 2 * nprocs) : NULL;
  MPI_Gather(info, 2, MPI_INT, allinfo, 2, MPI_INT, 0, MPI_COMM_WORLD);
  if (rank == 0)
    for (int r = 0; r < nprocs; r++) { cnts[r] = allinfo[2 * r]; displ[r] = allinfo[2 * r + 1]; }
  double *zero = NULL;
  const double *src = d ? d + plane * lo[2] : (zero = calloc((size_t)cnt + 1, sizeof(double)));
  MPI_Gatherv(src, cnt, MPI_DOUBLE, global, cnts, displ, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  free(zero); free(cnts); free(displ); free(allinfo);
}

/* scatter a global array (valid on rank 0) into the local grid function */
static void scatter_gf(const cGH *GH, int vi, int tl, const double *global) {
  CCTK_REAL *d = CCTKi_VarPtr(vi, tl);
  size_t plane = (size_t)GH->cctk_lsh[0] * GH->cctk_lsh[1];
  int *cnts = NULL, *displ = NULL;
  int mine[2] = {(int)(plane * GH->cctk_lsh[2]), (int)(plane * GH->cctk_lbnd[2])};
  int *all = rank == 0 ? malloc(sizeof(int) * 2 * nprocs) : NULL;
  MPI_Gather(mine, 2, MPI_INT, all, 2, MPI_INT, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    cnts = malloc(sizeof(int) * nprocs); displ = malloc(sizeof(int) * nprocs);
    for (int r = 0; r < nprocs; r++) { cnts[r] = all[2 * r]; displ[r] = all[2 * r + 1]; }
  }
  MPI_Scatterv(global, cnts, displ, MPI_DOUBLE, d, mine[0], MPI_DOUBLE, 0, MPI_COMM_WORLD);
  free(cnts); free(displ); free(all);
}

static int nearest_index(const cGH *GH, int d, double coord) {
  double dx = GH->cctk_delta_space[d];
  int n = GH->cctk_gsh[d];
  if (dx <= 0) return 0;
  int i = (int)floor((coord - GH->cctk_origin_space[d]) / dx + 0.5);
  if (i < 0) i = 0;
  if (i > n - 1) i = n - 1;
  return i;
}

/* coordinate of a global index; interpolate between both ends like Carpet does so
 * that symmetric grids give exact zeros */
static double coord_of(const cGH *GH, int d, int gidx) {
  int n = GH->cctk_gsh[d];
  if (n < 2) return GH->cctk_origin_space[d];
  double lo = GH->cctk_origin_space[d], hi = lo + GH->cctk_delta_space[d] * (n - 1);
  return (lo * (n - 1 - gidx) + hi * gidx) / (n - 1);
}

/* ------------------------------------------------------------ IOBasic */
static void output_info(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_BASIC.outInfo_vars, vis, &nvi, CCTKI_MAX_VARS);
  if (!nvi) return;
  char reds[256];
  snprintf(reds, sizeof reds, "%s", P_BASIC.outInfo_reductions);
  int handles[8], nh = 0;
  char *save = NULL;
  for (char *t = strtok_r(reds, " \t,", &save); t && nh < 8; t = strtok_r(NULL, " \t,", &save)) {
    int h = CCTK_ReductionHandle(t);
    if (h > 0) handles[nh++] = h;
  }
  static int lines = 0;
  char hdr1[8192] = "", hdr2[8192] = "", row[8192] = "";
  int o1 = snprintf(hdr1, sizeof hdr1, "%10s %14s |", "Iteration", "Time");
  int o2 = snprintf(hdr2, sizeof hdr2, "%10s %14s |", "", "");
  int o3 = snprintf(row, sizeof row, "%10d %14.8g |", GH->cctk_iteration, GH->cctk_time);
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    int isgf = CCTK_GroupTypeFromVarI(vi) == CCTK_GF;
    int n = isgf ? nh : 1;
    double res[8];
    int hv[8];
    for (int i = 0; i < n; i++) hv[i] = isgf ? handles[i] : CCTKI_RED_MAX;
    CCTKi_ReduceVarMulti(GH, vi, n, hv, res);
    int width = 14 * n + (n - 1);
    o1 += snprintf(hdr1 + o1, sizeof hdr1 - (size_t)o1, " %-*.*s |", width, width, short_name(vi));
    for (int i = 0; i < n; i++) {
      o2 += snprintf(hdr2 + o2, sizeof hdr2 - (size_t)o2, " %14.14s", isgf ? CCTKi_ReductionName(hv[i]) : "value");
      o3 += snprintf(row + o3, sizeof row - (size_t)o3, " %14.8g", res[i]);
    }
    o2 += snprintf(hdr2 + o2, sizeof hdr2 - (size_t)o2, " |");
    o3 += snprintf(row + o3, sizeof row - (size_t)o3, " |");
    /* snprintf returns the length it wanted: stop before an offset passes the buffer end */
    if (o1 >= (int)sizeof hdr1 - 64 || o2 >= (int)sizeof hdr2 - 64 || o3 >= (int)sizeof row - 64) break;
  }
  if (rank == 0) {
    if (lines % 20 == 0) {
      size_t L = strlen(hdr1);
      char *dash = malloc(L + 1);
      memset(dash, '-', L);
      dash[L] = 0;
      printf("%s\n%s\n%s\n%s\n", dash, hdr1, hdr2, dash);
      free(dash);
    }
    printf("%s\n", row);
    fflush(stdout);
  }
  lines++;
}

/* ----------------------------------------------------------- IOScalar */
static void output_scalar(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_SCALAR.outScalar_vars, vis, &nvi, CCTKI_MAX_VARS);
  if (!nvi) return;
  char reds[512];
  snprintf(reds, sizeof reds, "%s", P_SCALAR.outScalar_reductions);
  int handles[16], nh = 0;
  char names[16][32];
  char *save = NULL;
  for (char *t = strtok_r(reds, " \t,", &save); t && nh < 16; t = strtok_r(NULL, " \t,", &save)) {
    int h = CCTK_ReductionHandle(t);
    if (h > 0) { handles[nh] = h; snprintf(names[nh], 32, "%s", t); nh++; }
  }
  double *res = malloc(sizeof(double) * (size_t)nvi * nh + 1);
  for (int v = 0; v < nvi; v++) CCTKi_ReduceVarMulti(GH, vis[v], nh, handles, res + (size_t)v * nh);
  if (rank == 0) {
    int pr = prec();
    for (int v = 0; v < nvi; v++) {
      int vi = vis[v];
      char vn[256];
      file_var_name(vi, vn, sizeof vn);
      for (int h = 0; h < nh; h++) {
        char fn[PATH_MAX + 512];
        int isnew;
        if (P_SCALAR.one_file_per_group) {
          char *gn = CCTK_GroupNameFromVarI(vi);
          char *s = strstr(gn, "::");
          snprintf(fn, sizeof fn, "%s/%s.%s.asc", out_dir, s ? s + 2 : gn, names[h]);
          free(gn);
          (void)fn; /* group files are written below */
          continue;
        }
        snprintf(fn, sizeof fn, "%s/%s.%s.asc", out_dir, vn, names[h]);
        FILE *f = open_out(fn, &isnew);
        if (!f) continue;
        if (isnew)
          fprintf(f, "# Scalar ASCII output created by CarpetIOScalar\n%s# parameter filename: \"%s\"\n#\n# %s (%s)\n# 1:iteration 2:time 3:data\n",
                  created_line, CCTKi_ParFileName(), CCTKi_vars[vi].fullname, short_name(vi));
        fprintf(f, "%d %.*g %.*g\n", GH->cctk_iteration, pr, GH->cctk_time, pr, res[(size_t)v * nh + h]);
        fclose(f);
      }
    }
    if (P_SCALAR.one_file_per_group) {
      for (int h = 0; h < nh; h++) {
        int v = 0;
        while (v < nvi) {
          int gi = CCTK_GroupIndexFromVarI(vis[v]);
          int v1 = v;
          while (v1 < nvi && CCTK_GroupIndexFromVarI(vis[v1]) == gi) v1++;
          char fn[PATH_MAX + 512];
          int isnew;
          snprintf(fn, sizeof fn, "%s/%s.%s.asc", out_dir, CCTKi_groups[gi].name, names[h]);
          FILE *f = open_out(fn, &isnew);
          if (f) {
            if (isnew) {
              fprintf(f, "# Scalar ASCII output created by CarpetIOScalar\n%s# parameter filename: \"%s\"\n#\n# 1:iteration 2:time",
                      created_line, CCTKi_ParFileName());
              for (int w = v; w < v1; w++) fprintf(f, " %d:%s", 3 + w - v, short_name(vis[w]));
              fprintf(f, "\n");
            }
            fprintf(f, "%d %.*g", GH->cctk_iteration, prec(), GH->cctk_time);
            for (int w = v; w < v1; w++) fprintf(f, " %.*g", prec(), res[(size_t)w * nh + h]);
            fprintf(f, "\n");
            fclose(f);
          }
          v = v1;
        }
      }
    }
  }
  free(res);
}

/* ------------------------------------------------------------ IOASCII */
static void ascii_file_header(FILE *f, int vi, const char *dirname, const char *kind) {
  fprintf(f, "# %s ASCII output created by CarpetIOASCII\n%s# parameter filename: \"%s\"\n#\n# %s %s (%s)\n#\n", kind,
          created_line, CCTKi_ParFileName(), short_name(vi), dirname, short_name(vi));
}

static void ascii_block_header(FILE *f, const cGH *GH) {
  fprintf(f, "# iteration %d   time %.*g\n# time level 0\n# refinement level 0   multigrid level 0   map 0   component 0\n",
          GH->cctk_iteration, prec(), GH->cctk_time);
  fprintf(f, "# column format: 1:it\t2:tl\t3:rl 4:c 5:ml\t6:ix 7:iy 8:iz\t9:time\t10:x 11:y 12:z\t13:data\n");
}

static void output_1d(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_ASCII.out1D_vars, vis, &nvi, CCTKI_MAX_VARS);
  int c0[3];
  for (int d = 0; d < 3; d++) c0[d] = nearest_index(GH, d, 0.0);
  int nmax = GH->cctk_gsh[0];
  if (GH->cctk_gsh[1] > nmax) nmax = GH->cctk_gsh[1];
  if (GH->cctk_gsh[2] > nmax) nmax = GH->cctk_gsh[2];
  int *gi = malloc(sizeof(int) * nmax), *gj = malloc(sizeof(int) * nmax), *gk = malloc(sizeof(int) * nmax);
  double *val = malloc(sizeof(double) * nmax);
  int pr = prec();
  int enabled[4] = {P_ASCII.out1D_x, P_ASCII.out1D_y, P_ASCII.out1D_z, P_ASCII.out1D_d};
  const char *dn[4] = {"x", "y", "z", "d"};
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    if (CCTK_GroupTypeFromVarI(vi) != CCTK_GF || CCTK_VarTypeI(vi) != CCTK_VARIABLE_REAL) continue;
    for (int dir = 0; dir < 4; dir++) {
      if (!enabled[dir]) continue;
      int n;
      if (dir < 3) {
        n = GH->cctk_gsh[dir];
        for (int p = 0; p < n; p++) {
          int idx[3] = {c0[0], c0[1], c0[2]};
          idx[dir] = p;
          gi[p] = idx[0]; gj[p] = idx[1]; gk[p] = idx[2];
        }
      } else {
        n = GH->cctk_gsh[0];
        if (GH->cctk_gsh[1] < n) n = GH->cctk_gsh[1];
        if (GH->cctk_gsh[2] < n) n = GH->cctk_gsh[2];
        for (int p = 0; p < n; p++) gi[p] = gj[p] = gk[p] = p;
      }
      extract_points(GH, vi, n, gi, gj, gk, val);
      if (rank != 0) continue;
      char vn[256], fn[PATH_MAX + 512];
      file_var_name(vi, vn, sizeof vn);
      snprintf(fn, sizeof fn, "%s/%s.%s.asc", out_dir, vn, dn[dir]);
      int isnew;
      FILE *f = open_out(fn, &isnew);
      if (!f) continue;
      if (isnew) ascii_file_header(f, vi, dn[dir], "1D");
      ascii_block_header(f, GH);
      for (int p = 0; p < n; p++) {
        if (dir < 3)
          fprintf(f, "%d\t0\t0 0 0\t%d %d %d\t%.*g\t%.*g %.*g %.*g\t%.*g\n", GH->cctk_iteration, gi[p], gj[p], gk[p], pr,
                  GH->cctk_time, pr, coord_of(GH, 0, gi[p]), pr, coord_of(GH, 1, gj[p]), pr, coord_of(GH, 2, gk[p]), pr, val[p]);
        else
          fprintf(f, "%d\t0 0 0 0\t%d %d %d\t%.*g\t%.*g %.*g %.*g\t%.*g\n", GH->cctk_iteration, gi[p], gj[p], gk[p], pr,
                  GH->cctk_time, pr, coord_of(GH, 0, gi[p]), pr, coord_of(GH, 1, gj[p]), pr, coord_of(GH, 2, gk[p]), pr, val[p]);
      }
      fprintf(f, "\n\n");
      fclose(f);
    }
  }
  free(gi); free(gj); free(gk); free(val);
}

static void output_2d(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_ASCII.out2D_vars, vis, &nvi, CCTKI_MAX_VARS);
  int c0[3];
  for (int d = 0; d < 3; d++) c0[d] = nearest_index(GH, d, 0.0);
  static const int planes[3][3] = {{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}; /* xy, xz, yz: (fast, slow, normal) */
  static const char *pn[3] = {"xy", "xz", "yz"};
  int pr = prec();
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    if (CCTK_GroupTypeFromVarI(vi) != CCTK_GF || CCTK_VarTypeI(vi) != CCTK_VARIABLE_REAL) continue;
    for (int pl = 0; pl < 3; pl++) {
      int a = planes[pl][0], b = planes[pl][1], c = planes[pl][2];
      int na = GH->cctk_gsh[a], nb = GH->cctk_gsh[b], n = na * nb;
      int *g[3];
      for (int d = 0; d < 3; d++) g[d] = malloc(sizeof(int) * n);
      double *val = malloc(sizeof(double) * n);
      for (int jb = 0; jb < nb; jb++)
        for (int ia = 0; ia < na; ia++) {
          int p = ia + na * jb;
          g[a][p] = ia; g[b][p] = jb; g[c][p] = c0[c];
        }
      extract_points(GH, vi, n, g[0], g[1], g[2], val);
      if (rank == 0) {
        char vn[256], fn[PATH_MAX + 512];
        file_var_name(vi, vn, sizeof vn);
        snprintf(fn, sizeof fn, "%s/%s.%s.asc", out_dir, vn, pn[pl]);
        int isnew;
        FILE *f = open_out(fn, &isnew);
        if (f) {
          if (isnew) ascii_file_header(f, vi, pn[pl], "2D");
          ascii_block_header(f, GH);
          for (int jb = 0; jb < nb; jb++) {
            for (int ia = 0; ia < na; ia++) {
              int p = ia + na * jb;
              fprintf(f, "%d\t0\t0 0 0\t%d %d %d\t%.*g\t%.*g %.*g %.*g\t%.*g\n", GH->cctk_iteration, g[0][p], g[1][p], g[2][p],
                      pr, GH->cctk_time, pr, coord_of(GH, 0, g[0][p]), pr, coord_of(GH, 1, g[1][p]), pr,
                      coord_of(GH, 2, g[2][p]), pr, val[p]);
            }
            fprintf(f, "\n");
          }
          fprintf(f, "\n");
          fclose(f);
        }
      }
      for (int d = 0; d < 3; d++) free(g[d]);
      free(val);
    }
  }
}

static void output_3d_ascii(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_ASCII.out3D_vars, vis, &nvi, CCTKI_MAX_VARS);
  size_t N = (size_t)GH->cctk_gsh[0] * GH->cctk_gsh[1] * GH->cctk_gsh[2];
  double *glob = rank == 0 ? malloc(sizeof(double) * N) : NULL;
  int pr = prec();
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    if (CCTK_GroupTypeFromVarI(vi) != CCTK_GF || CCTK_VarTypeI(vi) != CCTK_VARIABLE_REAL) continue;
    CCTKi_GatherGF(GH, vi, 0, glob);
    if (rank != 0) continue;
    char vn[256], fn[PATH_MAX + 512];
    file_var_name(vi, vn, sizeof vn);
    snprintf(fn, sizeof fn, "%s/%s.xyz.asc", out_dir, vn);
    int isnew;
    FILE *f = open_out(fn, &isnew);
    if (!f) continue;
    if (isnew) ascii_file_header(f, vi, "xyz", "3D");
    ascii_block_header(f, GH);
    for (int k = 0; k < GH->cctk_gsh[2]; k++) {
      for (int j = 0; j < GH->cctk_gsh[1]; j++) {
        for (int i = 0; i < GH->cctk_gsh[0]; i++)
          fprintf(f, "%d\t0\t0 0 0\t%d %d %d\t%.*g\t%.*g %.*g %.*g\t%.*g\n", GH->cctk_iteration, i, j, k, pr, GH->cctk_time,
                  pr, coord_of(GH, 0, i), pr, coord_of(GH, 1, j), pr, coord_of(GH, 2, k), pr,
                  glob[i + (size_t)GH->cctk_gsh[0] * (j + (size_t)GH->cctk_gsh[1] * k)]);
        fprintf(f, "\n");
      }
      fprintf(f, "\n");
    }
    fclose(f);
  }
  free(glob);
}

static void output_0d(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_ASCII.out0D_vars, vis, &nvi, CCTKI_MAX_VARS);
  int c0[3];
  for (int d = 0; d < 3; d++) c0[d] = nearest_index(GH, d, 0.0);
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    double val = 0;
    if (CCTK_GroupTypeFromVarI(vi) == CCTK_GF) extract_points(GH, vi, 1, &c0[0], &c0[1], &c0[2], &val);
    else { CCTK_REAL *d = CCTKi_VarPtr(vi, 0); val = d ? *d : 0; }
    if (rank != 0) continue;
    char vn[256], fn[PATH_MAX + 512];
    file_var_name(vi, vn, sizeof vn);
    snprintf(fn, sizeof fn, "%s/%s..asc", out_dir, vn);
    int isnew;
    FILE *f = open_out(fn, &isnew);
    if (!f) continue;
    if (isnew)
      fprintf(f, "# 0D ASCII output created by CarpetIOASCII\n%s# parameter filename: \"%s\"\n#\n# %s (%s)\n# 1:iteration 2:time 3:data\n",
              created_line, CCTKi_ParFileName(), CCTKi_vars[vi].fullname, short_name(vi));
    fprintf(f, "%d %.*g %.*g\n", GH->cctk_iteration, prec(), GH->cctk_time, prec(), val);
    fclose(f);
  }
}

/* --------------------------------------------------------------- HDF5 */
static void h5_attr_int(hid_t obj, const char *name, int n, const int *v) {
  hsize_t dims = (hsize_t)n;
  /* one value: a scalar attribute, as Carpet writes them (kuibit and other readers expect that) */
  hid_t sp = n == 1 ? H5Screate(H5S_SCALAR) : H5Screate_simple(1, &dims, NULL);
  hid_t a = H5Acreate2(obj, name, H5T_NATIVE_INT, sp, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, H5T_NATIVE_INT, v);
  H5Aclose(a);
  H5Sclose(sp);
}

static void h5_attr_double(hid_t obj, const char *name, int n, const double *v) {
  hsize_t dims = (hsize_t)n;
  /* one value: a scalar attribute, as Carpet writes them (kuibit and other readers expect that) */
  hid_t sp = n == 1 ? H5Screate(H5S_SCALAR) : H5Screate_simple(1, &dims, NULL);
  hid_t a = H5Acreate2(obj, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, H5T_NATIVE_DOUBLE, v);
  H5Aclose(a);
  H5Sclose(sp);
}

static void h5_attr_string(hid_t obj, const char *name, const char *s) {
  hid_t t = H5Tcopy(H5T_C_S1);
  H5Tset_size(t, strlen(s) + 1);
  hid_t sp = H5Screate(H5S_SCALAR);
  hid_t a = H5Acreate2(obj, name, t, sp, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, t, s);
  H5Aclose(a);
  H5Sclose(sp);
  H5Tclose(t);
}

static int h5_read_attr_int(hid_t obj, const char *name, int *v) {
  if (H5Aexists(obj, name) <= 0) return -1;
  hid_t a = H5Aopen(obj, name, H5P_DEFAULT);
  H5Aread(a, H5T_NATIVE_INT, v);
  H5Aclose(a);
  return 0;
}

static int h5_read_attr_double(hid_t obj, const char *name, double *v) {
  if (H5Aexists(obj, name) <= 0) return -1;
  hid_t a = H5Aopen(obj, name, H5P_DEFAULT);
  H5Aread(a, H5T_NATIVE_DOUBLE, v);
  H5Aclose(a);
  return 0;
}

static char *all_params_string(void) {
  size_t cap = 65536, len = 0;
  char *s = malloc(cap);
  s[0] = 0;
  for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
    char *v = CCTKi_ParamValueString(p);
    size_t need = strlen(p->thorn) + strlen(p->name) + strlen(v) + 16;
    if (len + need >= cap) { cap = 2 * cap + need; s = realloc(s, cap); }
    len += (size_t)sprintf(s + len, "%s::%s = %s\n", p->thorn, p->name, v);
    free(v);
  }
  return s;
}

static hid_t h5_open_or_create(const char *fn, int *isnew) {
  int dummy;
  FILE *probe = NULL;
  (void)probe;
  hid_t f = -1;
  /* use the same "first write truncates" logic as the ASCII files */
  int known = 0;
  for (int i = 0; i < nfiles; i++) if (!strcmp(files[i].name, fn)) known = 1;
  if (!known) {
    FILE *tmp = open_out(fn, &dummy); /* registers the file name */
    if (tmp) fclose(tmp);
    if (dummy) { unlink(fn); }
  }
  H5E_BEGIN_TRY { f = H5Fopen(fn, H5F_ACC_RDWR, H5P_DEFAULT); } H5E_END_TRY;
  *isnew = 0;
  if (f < 0) {
    f = H5Fcreate(fn, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    *isnew = 1;
  }
  return f;
}

static void write_global_attrs(hid_t f) {
  if (H5Lexists(f, "Parameters and Global Attributes", H5P_DEFAULT) > 0) return;
  hid_t g = H5Gcreate2(f, "Parameters and Global Attributes", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  int one = 1;
  h5_attr_int(g, "nioprocs", 1, &one);
  h5_attr_int(g, "carpet_reflevels", 1, &one);
  h5_attr_string(g, "Created by", "SpecCosmo standalone");
  char *ps = all_params_string();
  hid_t t = H5Tcopy(H5T_C_S1);
  H5Tset_size(t, strlen(ps) + 1);
  hid_t sp = H5Screate(H5S_SCALAR);
  hid_t d = H5Dcreate2(g, "All Parameters", t, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, ps);
  H5Dclose(d); H5Sclose(sp); H5Tclose(t);
  free(ps);
  H5Gclose(g);
}

/* XDMF index, rewritten after every output */
typedef struct { int vi; int n, cap; int *it; double *time, (*origin)[3], (*delta)[3]; } xdmf_t;
static xdmf_t *xd = NULL;
static int nxd = 0;

static void xdmf_add(const cGH *GH, int vi, const char *h5name, const char *link) {
  xdmf_t *x = NULL;
  for (int i = 0; i < nxd; i++) if (xd[i].vi == vi) x = &xd[i];
  if (!x) {
    xd = realloc(xd, sizeof(xdmf_t) * (size_t)(nxd + 1));
    x = &xd[nxd++];
    memset(x, 0, sizeof *x);
    x->vi = vi;
  }
  if (x->n == x->cap) {
    x->cap = x->cap ? 2 * x->cap : 16;
    x->it = realloc(x->it, sizeof(int) * x->cap);
    x->time = realloc(x->time, sizeof(double) * x->cap);
    x->origin = realloc(x->origin, sizeof(double[3]) * x->cap);
    x->delta = realloc(x->delta, sizeof(double[3]) * x->cap);
  }
  x->it[x->n] = GH->cctk_iteration;
  x->time[x->n] = GH->cctk_time;
  if (CCTK_Equals(P_HDF5.xdmf_time, "scale_factor") || CCTK_Equals(P_HDF5.xdmf_time, "age")) {
    double a, age;
    cosmic_clock(GH, &a, &age);
    double t = CCTK_Equals(P_HDF5.xdmf_time, "age") ? age : a;
    if (isfinite(t)) x->time[x->n] = t;
    else {
      static int warned = 0;
      if (!warned++) CCTK_VWarn(1, __LINE__, __FILE__, "IOHDF5", "xdmf_time = \"%s\" needs MHD_Analysis; using the simulation time", P_HDF5.xdmf_time);
    }
  }
  for (int d = 0; d < 3; d++) { x->origin[x->n][d] = GH->cctk_origin_space[d]; x->delta[x->n][d] = GH->cctk_delta_space[d]; }
  x->n++;
  char fn[PATH_MAX + 512], vn[256];
  file_var_name(vi, vn, sizeof vn);
  snprintf(fn, sizeof fn, "%s/%s.xmf", out_dir, vn);
  FILE *f = fopen(fn, "w");
  if (!f) return;
  const int *n = GH->cctk_gsh;
  fprintf(f, "<?xml version=\"1.0\" ?>\n<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n<Xdmf Version=\"2.0\">\n <Domain>\n");
  fprintf(f, "  <Grid Name=\"%s\" GridType=\"Collection\" CollectionType=\"Temporal\">\n", short_name(vi));
  for (int s = 0; s < x->n; s++) {
    fprintf(f, "   <Grid Name=\"it%d\" GridType=\"Uniform\">\n    <Time Value=\"%.17g\"/>\n", x->it[s], x->time[s]);
    fprintf(f, "    <Topology TopologyType=\"3DCoRectMesh\" Dimensions=\"%d %d %d\"/>\n", n[2], n[1], n[0]);
    fprintf(f, "    <Geometry GeometryType=\"ORIGIN_DXDYDZ\">\n");
    fprintf(f, "     <DataItem Dimensions=\"3\" Format=\"XML\">%.17g %.17g %.17g</DataItem>\n", x->origin[s][2], x->origin[s][1], x->origin[s][0]);
    fprintf(f, "     <DataItem Dimensions=\"3\" Format=\"XML\">%.17g %.17g %.17g</DataItem>\n", x->delta[s][2], x->delta[s][1], x->delta[s][0]);
    fprintf(f, "    </Geometry>\n");
    fprintf(f, "    <Attribute Name=\"%s\" AttributeType=\"Scalar\" Center=\"Node\">\n", short_name(vi));
    fprintf(f, "     <DataItem Dimensions=\"%d %d %d\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">%s:/xdmf/it%010d</DataItem>\n",
            n[2], n[1], n[0], h5name, x->it[s]);
    fprintf(f, "    </Attribute>\n   </Grid>\n");
  }
  fprintf(f, "  </Grid>\n </Domain>\n</Xdmf>\n");
  fclose(f);
  (void)link;
}

static void output_hdf5(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(P_HDF5.out_vars, vis, &nvi, CCTKI_MAX_VARS);
  size_t N = (size_t)GH->cctk_gsh[0] * GH->cctk_gsh[1] * GH->cctk_gsh[2];
  double *glob = rank == 0 ? malloc(sizeof(double) * N) : NULL;
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v];
    if (CCTK_GroupTypeFromVarI(vi) != CCTK_GF || CCTK_VarTypeI(vi) != CCTK_VARIABLE_REAL) continue;
    CCTKi_GatherGF(GH, vi, 0, glob);
    if (rank != 0) continue;
    char vn[256], fn[PATH_MAX + 512], base[300];
    if (P_HDF5.one_file_per_group) {
      snprintf(vn, sizeof vn, "%s", CCTKi_groups[CCTK_GroupIndexFromVarI(vi)].name);
    } else file_var_name(vi, vn, sizeof vn);
    snprintf(base, sizeof base, "%s.h5", vn);
    snprintf(fn, sizeof fn, "%s/%s", out_dir, base);
    int isnew;
    hid_t f = h5_open_or_create(fn, &isnew);
    if (f < 0) CCTKi_Fatal("cannot create or open the output file %s (disk full, quota, or no permission?)", fn);
    write_global_attrs(f);
    const int *n = GH->cctk_gsh;
    int ng = P_HDF5.output_ghost_points ? 0 : GH->cctk_nghostzones[0];
    int lo[3], ext[3];
    for (int d = 0; d < 3; d++) {
      int g = P_HDF5.output_ghost_points ? 0 : GH->cctk_nghostzones[d];
      lo[d] = g;
      ext[d] = n[d] - 2 * g;
    }
    (void)ng;
    double *buf = glob;
    if (!P_HDF5.output_ghost_points) {
      buf = malloc(sizeof(double) * (size_t)ext[0] * ext[1] * ext[2]);
      for (int k = 0; k < ext[2]; k++)
        for (int j = 0; j < ext[1]; j++)
          for (int i = 0; i < ext[0]; i++)
            buf[i + (size_t)ext[0] * (j + (size_t)ext[1] * k)] =
                glob[(i + lo[0]) + (size_t)n[0] * ((j + lo[1]) + (size_t)n[1] * (k + lo[2]))];
    }
    hsize_t dims[3] = {(hsize_t)ext[2], (hsize_t)ext[1], (hsize_t)ext[0]};
    hid_t sp = H5Screate_simple(3, dims, NULL);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (P_HDF5.compression_level > 0) {
      hsize_t chunk[3] = {dims[0] > 32 ? 32 : dims[0], dims[1], dims[2]};
      H5Pset_chunk(dcpl, 3, chunk);
      H5Pset_shuffle(dcpl);
      H5Pset_deflate(dcpl, (unsigned)P_HDF5.compression_level);
    }
    char dname[512];
    snprintf(dname, sizeof dname, "%s it=%d tl=0 rl=0", CCTKi_vars[vi].fullname, GH->cctk_iteration);
    H5E_BEGIN_TRY { H5Ldelete(f, dname, H5P_DEFAULT); } H5E_END_TRY;
    hid_t d = H5Dcreate2(f, dname, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
    double origin[3], delta[3];
    int iorigin[3], level = 0, tl = 0, ml = 0, bbox[6] = {1, 1, 1, 1, 1, 1};
    int ngz[3] = {GH->cctk_nghostzones[0], GH->cctk_nghostzones[1], GH->cctk_nghostzones[2]};
    for (int k = 0; k < 3; k++) {
      origin[k] = GH->cctk_origin_space[k] + lo[k] * GH->cctk_delta_space[k];
      delta[k] = GH->cctk_delta_space[k];
      iorigin[k] = lo[k];
    }
    h5_attr_double(d, "origin", 3, origin);
    h5_attr_double(d, "delta", 3, delta);
    h5_attr_int(d, "iorigin", 3, iorigin);
    h5_attr_int(d, "level", 1, &level);
    h5_attr_int(d, "timestep", 1, &GH->cctk_iteration);
    h5_attr_double(d, "time", 1, &GH->cctk_time);
    {
      double ca, cage;
      cosmic_clock(GH, &ca, &cage);
      if (isfinite(ca)) h5_attr_double(d, "scale_factor", 1, &ca);
      if (isfinite(cage)) h5_attr_double(d, "age", 1, &cage);
    }
    h5_attr_int(d, "group_timelevel", 1, &tl);
    h5_attr_int(d, "carpet_mglevel", 1, &ml);
    h5_attr_int(d, "cctk_bbox", 6, bbox);
    h5_attr_int(d, "cctk_nghostzones", 3, ngz);
    h5_attr_string(d, "name", CCTKi_vars[vi].fullname);
    H5Dclose(d);
    /* simple-named hard link used by the XDMF index */
    if (H5Lexists(f, "xdmf", H5P_DEFAULT) <= 0) H5Gclose(H5Gcreate2(f, "xdmf", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
    char lname[64];
    snprintf(lname, sizeof lname, "xdmf/it%010d", GH->cctk_iteration);
    H5E_BEGIN_TRY { H5Ldelete(f, lname, H5P_DEFAULT); } H5E_END_TRY;
    H5Lcreate_hard(f, dname, f, lname, H5P_DEFAULT, H5P_DEFAULT);
    H5Pclose(dcpl);
    H5Sclose(sp);
    H5Fclose(f);
    if (buf != glob) free(buf);
    if (P_HDF5.output_xdmf && P_HDF5.output_ghost_points) xdmf_add(GH, vi, base, lname);
  }
  free(glob);
}

/* ------------------------------------------------------------- spectra */
/* a grid scalar of MHD_Analysis, NaN when absent; process 0's value (see README note 2) */
static double analysis_scalar(const cGH *GH, const char *name) {
  int vi = CCTK_VarIndex(name);
  const CCTK_REAL *p;
  return vi >= 0 && (p = CCTK_VarDataPtrI(GH, 0, vi)) ? *p : NAN;
}
/* the scale factor (mhd_analysis::scale_output, the physical a with a = 1 today) and the age of
 * the universe in seconds (mhd_analysis::univ_age) */
static void cosmic_clock(const cGH *GH, double *a, double *age) {
  *a = analysis_scalar(GH, "mhd_analysis::scale_output");
  *age = analysis_scalar(GH, "mhd_analysis::univ_age");
}

static int already_spectral(const char *name) { /* MHD_Analysis fields that hold spectra */
  char low[256];
  snprintf(low, sizeof low, "%s", name);
  for (char *c = low; *c; c++) *c = (char)tolower((unsigned char)*c);
  return strstr(low, "psd") || strstr(low, "spec");
}

/* the name of the vector whose x component is vi (x at position p): b_x_out -> b_out, Polarx -> Polar */
static void vector_name(const char *comp, int p, char *out, size_t n) {
  char t[256];
  snprintf(t, sizeof t, "%s", comp);
  memmove(t + p, t + p + 1, strlen(t + p + 1) + 1);
  char *w = t;
  for (char *r = t; *r; r++)
    if (!(*r == '_' && w > t && w[-1] == '_')) *w++ = *r;
  *w = 0;
  while (w > t && w[-1] == '_') *--w = 0;
  snprintf(out, n, "%s", t);
}

static void spectrum_ascii(const cGH *GH, const char *name, const char *what, const sc_spectrum_t *S, double a,
                           double age) {
  char dir[PATH_MAX + 16], fn[PATH_MAX + 300];
  snprintf(dir, sizeof dir, "%s/spectra", out_dir);
  mkdir_p(dir);
  snprintf(fn, sizeof fn, "%s/%s.spectrum.asc", dir, name);
  int isnew;
  FILE *f = open_out(fn, &isnew);
  if (!f) CCTKi_Fatal("cannot create or open the output file %s (disk full, quota, or no permission?)", fn);
  if (isnew) {
    fprintf(f, "# SpecCosmo power spectrum of %s (%s)\n%s", name, what, created_line);
    fprintf(f, "# qhat = FFT(q)/N; shell s: (s-1/2) dk <= |k| < (s+1/2) dk; P = V shell_power/mode_count;\n"
               "# Delta2 = k_mean^3 P/(2 pi^2); longitudinal = |k.qhat|^2/k^2 part of shell_power (vectors).\n"
               "# k in inverse grid-coordinate units. One block per output time, separated by two blank lines.\n");
    fprintf(f, "# grid %d x %d x %d, box %.10g x %.10g x %.10g, dk %.10g, smallest Nyquist k %.10g\n", S->n[0],
            S->n[1], S->n[2], S->L[0], S->L[1], S->L[2], S->dk, S->k_nyquist);
    fprintf(f, "# columns: 1:k_lower 2:k_upper 3:k_center 4:k_mean 5:mode_count 6:shell_power 7:power_per_k "
               "8:P 9:Delta2 10:longitudinal 11:trusted\n");
  }
  fprintf(f, "\n\n# iteration %d time %.17g scale_factor %.17g age %.17g\n", GH->cctk_iteration, GH->cctk_time, a,
          age);
  fprintf(f, "# mean");
  for (int c = 0; c < S->ncomp; c++) fprintf(f, " %.17g", S->mean[c]);
  fprintf(f, " mean_square %.17g mean_square_raw %.17g variance %.17g k0_power %.17g parseval_error %.3g\n",
          S->mean_square, S->mean_square_raw, S->mean_square - S->dc_power, S->dc_power, S->parseval_error);
  for (int s = 0; s < S->nshells; s++)
    fprintf(f, "%.10g %.10g %.10g %.10g %.0f %.17g %.17g %.17g %.17g %.17g %d\n", S->k_lower[s], S->k_upper[s],
            S->k_center[s], S->k_mean[s], S->mode_count[s], S->shell_power[s], S->power_per_k[s], S->P[s],
            S->Delta2[s], S->longitudinal[s], (int)S->trusted[s]);
  fclose(f);
}

static void spectrum_hdf5(const cGH *GH, const char *name, const char *what, const sc_spectrum_t *S, double a,
                          double age) {
  char fn[PATH_MAX + 32];
  snprintf(fn, sizeof fn, "%s/spectra.h5", out_dir);
  int isnew;
  hid_t f = h5_open_or_create(fn, &isnew);
  if (f < 0) CCTKi_Fatal("cannot create or open the output file %s (disk full, quota, or no permission?)", fn);
  write_global_attrs(f);
  hid_t g;
  if (H5Lexists(f, name, H5P_DEFAULT) > 0) g = H5Gopen2(f, name, H5P_DEFAULT);
  else {
    g = H5Gcreate2(f, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    h5_attr_string(g, "quantity", what);
    h5_attr_string(g, "columns", "k_lower k_upper k_center k_mean mode_count shell_power power_per_k P Delta2 "
                                 "longitudinal trusted");
    h5_attr_int(g, "grid", 3, S->n);
    h5_attr_double(g, "box", 3, S->L);
    h5_attr_double(g, "dk", 1, &S->dk);
    h5_attr_double(g, "k_nyquist", 1, &S->k_nyquist);
  }
  char dname[64];
  snprintf(dname, sizeof dname, "it=%010d", GH->cctk_iteration);
  H5E_BEGIN_TRY { H5Ldelete(g, dname, H5P_DEFAULT); } H5E_END_TRY;
  hsize_t dims[2] = {(hsize_t)S->nshells, 11};
  double *buf = malloc(sizeof(double) * 11 * (S->nshells ? S->nshells : 1));
  const double *cols[11] = {S->k_lower, S->k_upper, S->k_center, S->k_mean, S->mode_count, S->shell_power,
                            S->power_per_k, S->P, S->Delta2, S->longitudinal, S->trusted};
  for (int s = 0; s < S->nshells; s++)
    for (int c = 0; c < 11; c++) buf[11 * s + c] = cols[c][s];
  hid_t sp = H5Screate_simple(2, dims, NULL);
  hid_t d = H5Dcreate2(g, dname, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
  h5_attr_int(d, "iteration", 1, &GH->cctk_iteration);
  h5_attr_double(d, "time", 1, &GH->cctk_time);
  h5_attr_double(d, "scale_factor", 1, &a);
  h5_attr_double(d, "age", 1, &age);
  h5_attr_double(d, "mean", S->ncomp, S->mean);
  h5_attr_double(d, "mean_square", 1, &S->mean_square);
  h5_attr_double(d, "mean_square_raw", 1, &S->mean_square_raw);
  h5_attr_double(d, "k0_power", 1, &S->dc_power);
  h5_attr_double(d, "parseval_error", 1, &S->parseval_error);
  H5Dclose(d);
  H5Sclose(sp);
  free(buf);
  H5Gclose(g);
  H5Fclose(f);
}

/* Characteristic strain h_c(f) of the gravitational-wave background (needs SpecGRMHD).
 *
 * GW energy density as in MHD_Analysis (Garrison & Ramirez 2017, eqs. 36-39) in the TT gauge:
 *   rho_GW = (1/8 pi) < dK^TT_ij dK^TT^ij >,  dK_ij = K_ij + H gamma_ij,  H = -<TrK>/3,
 * where TT is the transverse-traceless projection in Fourier space (Lambda_ij,kl(k)); without it
 * the scalar (density) modes enter eq. (36) with negative energy. With q_ij = dK_ij/gbar (indices
 * raised with the background metric gbar delta_ij), Omega_GW = sum over modes |Lambda q|^2/(3 H^2);
 * summing the modes in each shell gives Omega(shell), and
 *   Omega_GW(f) = dOmega/dln k = Omega(shell) k_mean/dk,
 *   h_c(f)      = sqrt(3 H^2 Omega_GW(f) / (2 pi^2 f^2))        (h_c^2 = f S_h),
 * with f = c k/(2 pi) (k in 1/m, the box is N dx in metres) at the simulation time, and
 * f_today = f * scale_output (redshifted; h_c and Omega are not propagated to today).
 * That relation assumes waves inside the horizon (f >> H/2pi); for frozen super-horizon modes it is
 * only formal. h_c_metric is the strain itself: the TT part of h_ij = (g_ij - <g_ij>)/a^2 with
 * <h_ij h^ij> = 2 int h_c^2 dln f, i.e. h_c_metric^2 = (shell power of h^TT)/2 * k/dk. */
static void output_gw_strain(cGH *GH, double a_today_units, double age) {
  const int ikxx = CCTK_VarIndex("SpecGRMHD::kxx"), igxx = CCTK_VarIndex("SpecGRMHD::gxx");
  if (ikxx < 0 || igxx < 0) return;
  const char *kn[6] = {"kxx", "kyy", "kzz", "kxy", "kxz", "kyz"}, *gn[6] = {"gxx", "gyy", "gzz", "gxy", "gxz", "gyz"};
  const CCTK_REAL *K[6], *G[6];
  for (int c = 0; c < 6; c++) {
    char t[64];
    snprintf(t, sizeof t, "SpecGRMHD::%s", kn[c]);
    K[c] = CCTK_VarDataPtrI(GH, 0, CCTK_VarIndex(t));
    snprintf(t, sizeof t, "SpecGRMHD::%s", gn[c]);
    G[c] = CCTK_VarDataPtrI(GH, 0, CCTK_VarIndex(t));
    if (!K[c] || !G[c]) return;
  }
  double H = -analysis_scalar(GH, "mhd_analysis::TrK_avg") / 3.0; /* 1/s (code units are seconds) */
  MPI_Bcast(&H, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD); /* the early return must agree on every rank */
  if (!(H > 0)) return;
  const int *ash = GH->cctk_ash, *lsh = GH->cctk_lsh, *ng = GH->cctk_nghostzones;
  const size_t npts = (size_t)ash[0] * ash[1] * ash[2];
  /* background metric: mean of the diagonal over the interior */
  double gs = 0, cnt = 0, tot[2];
  for (int k = ng[2]; k < lsh[2] - ng[2]; k++)
    for (int j = ng[1]; j < lsh[1] - ng[1]; j++)
      for (int i = ng[0]; i < lsh[0] - ng[0]; i++) {
        size_t o = i + (size_t)ash[0] * (j + (size_t)ash[1] * k);
        gs += G[0][o] + G[1][o] + G[2][o];
        cnt += 3;
      }
  double loc[2] = {gs, cnt};
  MPI_Allreduce(loc, tot, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  const double gbar = tot[0] / tot[1];
  CCTK_REAL *q = malloc(6 * npts * sizeof *q);
  if (!q) CCTKi_Fatal("gw strain: out of memory");
  for (size_t o = 0; o < npts; o++)
    for (int c = 0; c < 6; c++) q[c * npts + o] = (K[c][o] + H * G[c][o]) / gbar;
  const CCTK_REAL *qc[6];
  for (int c = 0; c < 6; c++) qc[c] = q + c * npts;
  sc_spectrum_t S, Sh;
  int ok = SC_SpectrumArrays(GH, qc, 6, SC_SPEC_TT, 1, &S) != 0;
  /* the metric perturbation itself: h_ij = (g_ij - <g_ij>)/a^2 with a^2 = gbar (mean subtracted) */
  for (size_t o = 0; o < npts; o++)
    for (int c = 0; c < 6; c++) q[c * npts + o] = G[c][o] / gbar;
  ok &= SC_SpectrumArrays(GH, qc, 6, SC_SPEC_TT, 1, &Sh) != 0;
  free(q);
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (ok && rank == 0) {
    const double c_light = 2.99792458e8, pi = 4.0 * atan(1.0);
    char dir[PATH_MAX + 16], fname[PATH_MAX + 300];
    snprintf(dir, sizeof dir, "%s/spectra", out_dir);
    mkdir_p(dir);
    snprintf(fname, sizeof fname, "%s/gw_strain.spectrum.asc", dir);
    int isnew;
    FILE *f = open_out(fname, &isnew);
    if (!f) CCTKi_Fatal("cannot create or open the output file %s (disk full, quota, or no permission?)", fname);
    if (isnew) {
      fprintf(f, "# SpecCosmo gravitational-wave spectrum: characteristic strain h_c(f)\n%s", created_line);
      fprintf(f, "# Omega_GW(f) = dOmega/dln k from the transverse-traceless part of dK_ij = K_ij + H gamma_ij\n"
                 "# (Garrison & Ramirez 2017, eqs. 36-39); h_c = sqrt(3 H^2 Omega_GW/(2 pi^2 f^2)) (h_c^2 = f S_h);\n"
                 "# f = c k/(2 pi) at the simulation time; f_today = f * scale_factor. One block per output time.\n"
                 "# Omega_nonTT_shell: the same sum for the rest of dK_ij (scalar/vector modes), for comparison.\n"
                 "# h_c assumes sub-horizon waves (f >> H/2pi); h_c_metric is from the TT metric perturbation\n"
                 "# h_ij = (g_ij - <g_ij>)/a^2, <h_ij h^ij> = 2 int h_c^2 dln f, valid on all scales.\n");
      fprintf(f, "# columns: 1:k[1/m] 2:f[Hz] 3:f_today[Hz] 4:mode_count 5:Omega_shell 6:Omega_GW(f) 7:h_c "
                 "8:Omega_nonTT_shell 9:h_c_metric 10:trusted\n");
    }
    double total = 0;
    for (int s = 0; s < S.nshells; s++) total += S.shell_power[s];
    fprintf(f, "\n\n# iteration %d time %.17g scale_factor %.17g age %.17g H %.17g Omega_GW_total %.17g "
               "f_H %.17g\n", GH->cctk_iteration, GH->cctk_time, a_today_units, age, H, total / (3 * H * H),
            H / (2 * pi));
    for (int s = 0; s < S.nshells; s++) {
      const double om = S.shell_power[s] / (3 * H * H), k = S.k_mean[s];
      if (!(k > 0)) continue;
      const double omf = om * k / S.dk, fr = c_light * k / (2 * pi);
      const double hc = sqrt(3 * H * H * omf / (2 * pi * pi * fr * fr));
      const double hcm = sqrt(0.5 * Sh.shell_power[s] * k / S.dk);
      fprintf(f, "%.10g %.10g %.10g %.0f %.17g %.17g %.17g %.17g %.17g %d\n", k, fr, fr * a_today_units,
              S.mode_count[s], om, omf, hc, S.longitudinal[s] / (3 * H * H), hcm, (int)S.trusted[s]);
    }
    fclose(f);
  }
  SC_SpectrumFree(&S);
  SC_SpectrumFree(&Sh);
}

static void output_spectra(cGH *GH) {
  int vis[CCTKI_MAX_VARS], nvi = 0;
  const char *list = P_SPEC.out_vars && *P_SPEC.out_vars ? P_SPEC.out_vars : P_HDF5.out_vars;
  int implicit = !(P_SPEC.out_vars && *P_SPEC.out_vars);
  CCTKi_ResolveVarOrGroupList(list, vis, &nvi, CCTKI_MAX_VARS);
  int n = 0;
  for (int v = 0; v < nvi; v++) { /* real grid functions only */
    int vi = vis[v];
    if (CCTK_GroupTypeFromVarI(vi) != CCTK_GF || CCTK_VarTypeI(vi) != CCTK_VARIABLE_REAL) continue;
    if (implicit && already_spectral(short_name(vi))) continue;
    vis[n++] = vi;
  }
  double a, age;
  cosmic_clock(GH, &a, &age);
  char *used = calloc(n ? n : 1, 1);
  for (int v = 0; v < n; v++) {
    if (used[v]) continue;
    int trip[3] = {vis[v], -1, -1}, pos = -1;
    if (P_SPEC.vectors) { /* is this the x component of a vector? */
      const char *nm = short_name(vis[v]);
      int grp = CCTK_GroupIndexFromVarI(vis[v]);
      for (int p = 0; nm[p] && pos < 0; p++) {
        if (nm[p] != 'x') continue;
        /* a component suffix, not a tensor index: gxx_diff and gxy_diff are not a vector */
        if (p > 0 && strchr("xyz", nm[p - 1])) continue;
        if (nm[p + 1] && nm[p + 1] != '_') continue;
        int w[2] = {-1, -1};
        for (int c = 0; c < 2; c++) {
          char t[256];
          snprintf(t, sizeof t, "%s", nm);
          t[p] = c ? 'z' : 'y';
          for (int u = 0; u < n; u++)
            if (!used[u] && u != v && CCTK_GroupIndexFromVarI(vis[u]) == grp && !strcmp(short_name(vis[u]), t))
              w[c] = u;
        }
        if (w[0] >= 0 && w[1] >= 0) {
          pos = p;
          trip[1] = vis[w[0]];
          trip[2] = vis[w[1]];
          used[w[0]] = used[w[1]] = 1;
        }
      }
    }
    used[v] = 1;
    sc_spectrum_t S;
    char name[300], what[600];
    if (pos >= 0) {
      char vn[256];
      vector_name(short_name(trip[0]), pos, vn, sizeof vn);
      snprintf(what, sizeof what, "vector (%s, %s, %s): sum of the component powers", short_name(trip[0]),
               short_name(trip[1]), short_name(trip[2]));
      if (SC_Spectrum(GH, trip, 3, SC_SPEC_VECTOR, P_SPEC.subtract_mean, &S) && rank == 0) {
        if (P_SPEC.ascii) spectrum_ascii(GH, vn, what, &S, a, age);
        if (P_SPEC.hdf5) spectrum_hdf5(GH, vn, what, &S, a, age);
      }
      SC_SpectrumFree(&S);
      if (P_SPEC.vector_magnitude) {
        snprintf(name, sizeof name, "%s_magnitude", vn);
        snprintf(what, sizeof what, "magnitude |(%s, %s, %s)|", short_name(trip[0]), short_name(trip[1]),
                 short_name(trip[2]));
        if (SC_Spectrum(GH, trip, 3, SC_SPEC_MAGNITUDE, P_SPEC.subtract_mean, &S) && rank == 0) {
          if (P_SPEC.ascii) spectrum_ascii(GH, name, what, &S, a, age);
          if (P_SPEC.hdf5) spectrum_hdf5(GH, name, what, &S, a, age);
        }
        SC_SpectrumFree(&S);
      }
      if (!P_SPEC.component_spectra) continue;
    }
    for (int c = 0; c < (pos >= 0 ? 3 : 1); c++) {
      file_var_name(trip[c], name, sizeof name);
      snprintf(what, sizeof what, "scalar %s", CCTKi_vars[trip[c]].fullname);
      if (SC_Spectrum(GH, &trip[c], 1, SC_SPEC_SCALAR, P_SPEC.subtract_mean, &S) && rank == 0) {
        if (P_SPEC.ascii) spectrum_ascii(GH, name, what, &S, a, age);
        if (P_SPEC.hdf5) spectrum_hdf5(GH, name, what, &S, a, age);
      }
      SC_SpectrumFree(&S);
    }
  }
  free(used);
  output_gw_strain(GH, a, age);
}

/* HDF5 output (and the spectra that follow it) every out_every iterations, or at values of the
 * scale factor or the age: listed in out_at, or each time ln(a) or ln(age) passes a multiple of
 * out_dlog. The state is the previous iteration's value, so a run restarted from a checkpoint
 * continues the same sequence. */
static double hdf5_prev = NAN; /* the previous iteration's value; checkpointed */
static int hdf5_due(cGH *GH) {
  if (CCTK_Equals(P_HDF5.out_when, "iteration")) return due(GH, P_HDF5.out_every);
  int use_age = CCTK_Equals(P_HDF5.out_when, "age"), use_time = CCTK_Equals(P_HDF5.out_when, "time");
  double a, age;
  cosmic_clock(GH, &a, &age);
  double x = use_time ? GH->cctk_time : use_age ? age : a;
  /* MHD_Analysis's scalars can differ between processes (README note 2): all follow process 0,
   * since the HDF5 output is collective */
  MPI_Bcast(&x, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  if (use_time) {
    if (!isfinite(x)) CCTKi_Fatal("IOHDF5::out_when = \"time\" needs a finite time (cctk_time is %g)", x);
  } else if (!(isfinite(x) && x > 0))
    CCTKi_Fatal("IOHDF5::out_when = \"%s\" needs a positive %s from MHD_Analysis (mhd_analysis::%s is %g)",
                P_HDF5.out_when, use_age ? "age" : "scale factor", use_age ? "univ_age" : "scale_output", x);
  double prev = hdf5_prev;
  int write = 0;
  if (P_HDF5.out_at && *P_HDF5.out_at) {
    const char *p = P_HDF5.out_at;
    char *end;
    for (double v = strtod(p, &end); end != p; p = end, v = strtod(p, &end))
      if (isfinite(prev) ? (prev < v && v <= x) : 0) write = 1;
  } else {
    if (!(P_HDF5.out_dlog > 0)) CCTKi_Fatal("IOHDF5::out_when = \"%s\" needs out_at or out_dlog > 0", P_HDF5.out_when);
    /* logarithmic spacing needs positive values: with out_when = "time", t = 0 only writes the initial data */
    if (isfinite(prev) && prev > 0 && x > 0 && floor(log(x) / P_HDF5.out_dlog) != floor(log(prev) / P_HDF5.out_dlog))
      write = 1;
  }
  if (!isfinite(prev) && GH->cctk_iteration == 0) write = 1; /* the initial data */
  hdf5_prev = x;
  return write;
}

/* iteration, time, scale factor, age, Hubble parameter and GW strain at every step, to map any
 * output to a or age */
static void output_cosmology(const cGH *GH) {
  double a, age;
  cosmic_clock(GH, &a, &age);
  if (rank != 0 || (!isfinite(a) && !isfinite(age))) return;
  double a_code = analysis_scalar(GH, "mhd_analysis::aa_out_avg"), H = analysis_scalar(GH, "mhd_analysis::HH_out_avg");
  double strain = analysis_scalar(GH, "mhd_analysis::strain_avg");
  /* density parameter Omega = 8 pi G rho / (3 H^2): rho_out_total_avg in kg/m^3, HH_out_avg in
   * km/s/Mpc (MHD_Analysis: HH_out_avg = 3.085678e19 * H[1/s]); 1 on the Friedmann solution */
  double rho = analysis_scalar(GH, "mhd_analysis::rho_out_total_avg"), Hs = H / 3.085678e19;
  double omega = Hs != 0 ? 8.0 * M_PI * 6.6742867e-11 * rho / (3.0 * Hs * Hs) : NAN;
  char fn[PATH_MAX + 32];
  snprintf(fn, sizeof fn, "%s/cosmology.asc", out_dir);
  int isnew;
  FILE *f = open_out(fn, &isnew);
  if (!f) CCTKi_Fatal("cannot create or open the output file %s (disk full, quota, or no permission?)", fn);
  if (isnew)
    fprintf(f, "# SpecCosmo: MHD_Analysis at every iteration: scale factor (scale_output, a = 1 today), age of the "
               "universe in s (univ_age), scale factor in code units (aa_out_avg), Hubble parameter (HH_out_avg), "
               "gravitational-wave strain (strain_avg), density parameter 8 pi G rho_out_total_avg / (3 H^2) (1 at the "
               "critical density)\n%s"
               "# 1:iteration 2:time 3:scale_factor 4:age 5:aa_out_avg 6:hubble 7:strain 8:omega\n",
            created_line);
  fprintf(f, "%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", GH->cctk_iteration, GH->cctk_time, a, age, a_code, H,
          strain, omega);
  fclose(f);
}

/* --------------------------------------------------------------- driver */
void CCTKi_OutputGH(cGH *GH) {
  static int last_it = -1;
  if (GH->cctk_iteration == last_it) return;
  last_it = GH->cctk_iteration;
  if (due(GH, P_SCALAR.outScalar_every)) output_scalar(GH);
  if (due(GH, P_ASCII.out0D_every)) output_0d(GH);
  if (due(GH, P_ASCII.out1D_every)) output_1d(GH);
  if (due(GH, P_ASCII.out2D_every)) output_2d(GH);
  if (due(GH, P_ASCII.out3D_every)) output_3d_ascii(GH);
  int h5 = hdf5_due(GH);
  if (h5) output_hdf5(GH);
  if (P_SPEC.out_every == -1 ? h5 : due(GH, P_SPEC.out_every)) output_spectra(GH);
  output_cosmology(GH);
  if (due(GH, P_BASIC.outInfo_every)) output_info(GH);
}

void CCTKi_IOFinish(cGH *GH) { (void)GH; }

/* --------------------------------------------------------- checkpoints */
static int cp_iteration_of(const char *name) {
  int it;
  if (sscanf(name, "checkpoint.it%d.h5", &it) == 1) return it;
  return -1;
}

/* Keep the newest checkpoint_keep files at or before the iteration just written (never fewer than
 * that one). Checkpoints from LATER iterations in the same directory belong to an earlier run that got
 * further: they would outrank this run's on recovery = "auto", so they are renamed out of the way
 * (superseded.checkpoint.itN.h5) rather than deleted. */
static void prune_checkpoints(int current) {
  int keep = P_IO.checkpoint_keep;
  if (rank != 0) return;
  if (keep == 0) keep = 1;
  DIR *d = opendir(cp_dir);
  if (!d) return;
  int its[4096], n = 0;
  struct dirent *e;
  while ((e = readdir(d)) && n < 4096) {
    int it = cp_iteration_of(e->d_name);
    if (it > current && !strstr(e->d_name, ".tmp")) {
      char from[PATH_MAX + 64], to[PATH_MAX + 96];
      snprintf(from, sizeof from, "%s/checkpoint.it%d.h5", cp_dir, it);
      snprintf(to, sizeof to, "%s/superseded.checkpoint.it%d.h5", cp_dir, it);
      if (rename(from, to) == 0)
        printf("INFO (IO): checkpoint %s is from a later iteration of an earlier run: renamed to %s\n", from, to);
    } else if (it >= 0 && !strstr(e->d_name, ".tmp")) its[n++] = it;
  }
  closedir(d);
  if (keep < 0) return;
  for (int a = 0; a < n; a++)
    for (int b = a + 1; b < n; b++)
      if (its[b] > its[a]) { int t = its[a]; its[a] = its[b]; its[b] = t; }
  for (int i = keep; i < n; i++) {
    char fn[PATH_MAX + 64];
    snprintf(fn, sizeof fn, "%s/checkpoint.it%d.h5", cp_dir, its[i]);
    unlink(fn);
  }
}

int CCTKi_Checkpoint(cGH *GH, const char *reason) {
  static int last = -1;
  if (!P_HDF5.checkpoint) return 0;   /* as in Cactus: no checkpoint method active */
  if (GH->cctk_iteration == last) return 0;
  last = GH->cctk_iteration;
  size_t N = (size_t)GH->cctk_gsh[0] * GH->cctk_gsh[1] * GH->cctk_gsh[2];
  double *glob = rank == 0 ? malloc(sizeof(double) * N) : NULL;
  hid_t f = -1;
  char fn[PATH_MAX + 64], tmpfn[PATH_MAX + 80];
  if (rank == 0) {
    mkdir_p(cp_dir);
    snprintf(fn, sizeof fn, "%s/checkpoint.it%d.h5", cp_dir, GH->cctk_iteration);
    snprintf(tmpfn, sizeof tmpfn, "%s.tmp", fn);
    f = H5Fcreate(tmpfn, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (f < 0) CCTKi_Fatal("cannot create the checkpoint file %s (disk full, quota, or no permission?)", tmpfn);
    printf("INFO (IO): writing checkpoint (%s) at iteration %d to %s\n", reason, GH->cctk_iteration, fn);
    fflush(stdout);
    hid_t g = H5Gcreate2(f, "meta", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    h5_attr_int(g, "iteration", 1, &GH->cctk_iteration);
    h5_attr_double(g, "time", 1, &GH->cctk_time);
    h5_attr_double(g, "delta_time", 1, &GH->cctk_delta_time);
    h5_attr_double(g, "delta_space", 3, GH->cctk_delta_space);
    h5_attr_double(g, "origin_space", 3, GH->cctk_origin_space);
    h5_attr_int(g, "gsh", 3, GH->cctk_gsh);
    h5_attr_int(g, "nghostzones", 3, GH->cctk_nghostzones);
    h5_attr_int(g, "nprocs", 1, &nprocs);
    if (isfinite(hdf5_prev)) h5_attr_double(g, "hdf5_out_prev", 1, &hdf5_prev);
    /* parameters steered at runtime (e.g. by MHD_Analysis phase transitions) */
    hid_t ps = H5Gcreate2(g, "steered_parameters", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    for (const cctki_param_desc *p = CCTKi_param_table; p->name; p++) {
      if (!CCTKi_ParamWasSteered(p)) continue;
      char key[256];
      snprintf(key, sizeof key, "%s::%s", p->thorn, p->name);
      char *v = CCTKi_ParamValueString(p);
      h5_attr_string(ps, key, v);
      free(v);
    }
    H5Gclose(ps);
    char *all = all_params_string();
    h5_attr_string(g, "all_parameters", all);
    free(all);
    H5Gclose(g);
  }
  for (int gi = 0; gi < CCTKi_ngroups; gi++) {
    cctki_group *G = &CCTKi_groups[gi];
    if (!G->checkpoint || G->ntl_active <= 0 || G->ntl_declared > 3) continue;
    for (int k = 0; k < G->nvars; k++) {
      int vi = G->firstvar + k;
      for (int tl = 0; tl < G->ntl_active; tl++) {
        char dname[512];
        snprintf(dname, sizeof dname, "%s tl=%d", CCTKi_vars[vi].fullname, tl);
        hid_t sp, d;
        if (G->gtype == CCTK_GF) {
          if (G->vartype != CCTK_VARIABLE_REAL) continue;
          CCTKi_GatherGF(GH, vi, tl, glob);
          if (rank != 0) continue;
          hsize_t dims[3] = {(hsize_t)GH->cctk_gsh[2], (hsize_t)GH->cctk_gsh[1], (hsize_t)GH->cctk_gsh[0]};
          sp = H5Screate_simple(3, dims, NULL);
          d = H5Dcreate2(f, dname, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
          H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, glob);
        } else {
          if (rank != 0) continue;
          void *ptr = CCTKi_VarPtr(vi, tl);
          if (!ptr) continue;
          hsize_t n = G->gtype == CCTK_SCALAR ? 1 : (hsize_t)G->size[0] * G->size[1] * G->size[2];
          sp = H5Screate_simple(1, &n, NULL);
          hid_t ty = G->vartype == CCTK_VARIABLE_INT ? H5T_NATIVE_INT : H5T_NATIVE_DOUBLE;
          d = H5Dcreate2(f, dname, ty, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
          H5Dwrite(d, ty, H5S_ALL, H5S_ALL, H5P_DEFAULT, ptr);
        }
        H5Dclose(d);
        H5Sclose(sp);
      }
    }
  }
  if (rank == 0) {
    H5Fclose(f);
    rename(tmpfn, fn);
    prune_checkpoints(GH->cctk_iteration);
  }
  free(glob);
  MPI_Barrier(MPI_COMM_WORLD);
  return 0;
}

static int find_latest_checkpoint(char *fn, size_t n) {
  DIR *d = opendir(rec_dir);
  if (!d) return 0;
  int best = -1;
  struct dirent *e;
  while ((e = readdir(d))) {
    int it = cp_iteration_of(e->d_name);
    if (it > best && strstr(e->d_name, ".tmp") == NULL) best = it;
  }
  closedir(d);
  if (best < 0) return 0;
  snprintf(fn, n, "%s/checkpoint.it%d.h5", rec_dir, best);
  return 1;
}

int CCTKi_RecoverIfRequested(cGH *GH) {
  const char *mode = P_IO.recover;
  if (CCTK_Equals(mode, "no")) return 0;
  char fn[PATH_MAX + 64] = "";
  int found = 0;
  if (rank == 0) {
    if (CCTK_Equals(mode, "auto")) found = find_latest_checkpoint(fn, sizeof fn);
    else {
      if (strstr(P_IO.recover_file, ".h5")) snprintf(fn, sizeof fn, "%s/%s", rec_dir, P_IO.recover_file);
      else found = find_latest_checkpoint(fn, sizeof fn);
      if (fn[0] && access(fn, R_OK) == 0) found = 1;
    }
  }
  MPI_Bcast(&found, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (!found) {
    if (CCTK_Equals(mode, "manual")) CCTKi_Fatal("recover = manual but no checkpoint found in %s", rec_dir);
    if (rank == 0) printf("INFO (IO): no checkpoint found in %s - starting from initial data\n", rec_dir);
    return 0;
  }
  hid_t f = -1;
  double meta_d[1 + 1 + 3 + 3];
  int meta_i[1 + 3];
  if (rank == 0) {
    printf("INFO (IO): recovering from %s\n", fn);
    fflush(stdout);
    f = H5Fopen(fn, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) CCTKi_Fatal("cannot open checkpoint %s", fn);
    hid_t g = H5Gopen2(f, "meta", H5P_DEFAULT);
    h5_read_attr_int(g, "iteration", &meta_i[0]);
    h5_read_attr_int(g, "gsh", &meta_i[1]);
    h5_read_attr_double(g, "time", &meta_d[0]);
    h5_read_attr_double(g, "delta_time", &meta_d[1]);
    h5_read_attr_double(g, "delta_space", &meta_d[2]);
    h5_read_attr_double(g, "origin_space", &meta_d[5]);
    double pv = NAN;
    if (H5Aexists(g, "hdf5_out_prev") > 0) h5_read_attr_double(g, "hdf5_out_prev", &pv);
    hdf5_prev = pv;
    H5Gclose(g);
  }
  MPI_Bcast(&hdf5_prev, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(meta_i, 4, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(meta_d, 8, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  for (int d = 0; d < 3; d++)
    if (meta_i[1 + d] != GH->cctk_gsh[d]) CCTKi_Fatal("checkpoint grid size differs from the parameter file");
  GH->cctk_iteration = meta_i[0];
  GH->cctk_time = meta_d[0];
  GH->cctk_delta_time = meta_d[1];
  for (int d = 0; d < 3; d++) {
    GH->cctk_delta_space[d] = meta_d[2 + d];
    GH->cctk_origin_space[d] = meta_d[5 + d];
  }
  /* restore steered parameters */
  char *steer = NULL;
  int slen = 0;
  if (rank == 0) {
    hid_t ps = H5Gopen2(f, "meta/steered_parameters", H5P_DEFAULT);
#if H5_VERSION_GE(1, 12, 0)
    H5O_info2_t info;
    H5Oget_info3(ps, &info, H5O_INFO_NUM_ATTRS);
#elif H5_VERSION_GE(1, 10, 3)
    H5O_info_t info;  /* HDF5 1.10 (still common on clusters) */
    H5Oget_info2(ps, &info, H5O_INFO_NUM_ATTRS);
#else
    H5O_info_t info;
    H5Oget_info(ps, &info);
#endif
    size_t cap = 4096, len = 0;
    steer = malloc(cap);
    steer[0] = 0;
    for (hsize_t a = 0; a < info.num_attrs; a++) {
      hid_t at = H5Aopen_by_idx(ps, ".", H5_INDEX_NAME, H5_ITER_INC, a, H5P_DEFAULT, H5P_DEFAULT);
      char name[512];
      H5Aget_name(at, sizeof name, name);
      hid_t ty = H5Aget_type(at);
      size_t sz = H5Tget_size(ty);
      char *val = malloc(sz + 1);
      H5Aread(at, ty, val);
      val[sz] = 0;
      if (len + strlen(name) + sz + 4 >= cap) { cap = 2 * cap + sz + 600; steer = realloc(steer, cap); }
      len += (size_t)sprintf(steer + len, "%s\t%s\n", name, val);
      free(val);
      H5Tclose(ty);
      H5Aclose(at);
    }
    H5Gclose(ps);
    slen = (int)len + 1;
  }
  MPI_Bcast(&slen, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (rank != 0) steer = malloc((size_t)slen);
  MPI_Bcast(steer, slen, MPI_CHAR, 0, MPI_COMM_WORLD);
  for (char *line = strtok(steer, "\n"); line; line = strtok(NULL, "\n")) {
    char *tab = strchr(line, '\t');
    if (!tab) continue;
    *tab = 0;
    char *sep = strstr(line, "::");
    if (!sep) continue;
    *sep = 0;
    CCTKi_ParamsSetFromString(line, sep + 2, tab + 1, 1);
    if (rank == 0) printf("INFO (IO): restored steered parameter %s::%s = %s\n", line, sep + 2, tab + 1);
  }
  free(steer);
  /* variables */
  size_t N = (size_t)GH->cctk_gsh[0] * GH->cctk_gsh[1] * GH->cctk_gsh[2];
  double *glob = rank == 0 ? malloc(sizeof(double) * N) : NULL;
  for (int gi = 0; gi < CCTKi_ngroups; gi++) {
    cctki_group *G = &CCTKi_groups[gi];
    if (!G->checkpoint || G->ntl_active <= 0 || G->ntl_declared > 3) continue;
    for (int k = 0; k < G->nvars; k++) {
      int vi = G->firstvar + k;
      for (int tl = 0; tl < G->ntl_active; tl++) {
        char dname[512];
        snprintf(dname, sizeof dname, "%s tl=%d", CCTKi_vars[vi].fullname, tl);
        int exists = 0;
        if (rank == 0) exists = H5Lexists(f, dname, H5P_DEFAULT) > 0;
        MPI_Bcast(&exists, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (!exists) continue;
        if (G->gtype == CCTK_GF) {
          if (G->vartype != CCTK_VARIABLE_REAL) continue;
          if (rank == 0) {
            hid_t d = H5Dopen2(f, dname, H5P_DEFAULT);
            H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, glob);
            H5Dclose(d);
          }
          scatter_gf(GH, vi, tl, glob);
        } else {
          void *ptr = CCTKi_VarPtr(vi, tl);
          int n = G->gtype == CCTK_SCALAR ? 1 : G->size[0] * G->size[1] * G->size[2];
          int isint = G->vartype == CCTK_VARIABLE_INT;
          if (rank == 0) {
            hid_t d = H5Dopen2(f, dname, H5P_DEFAULT);
            H5Dread(d, isint ? H5T_NATIVE_INT : H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, ptr);
            H5Dclose(d);
          }
          MPI_Bcast(ptr, n, isint ? MPI_INT : MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
      }
    }
  }
  free(glob);
  if (rank == 0) H5Fclose(f);
  /* coordinate tables follow the (possibly expanded) grid */
  for (int d = 0; d < 3; d++) {
    CCTK_INT h = Coord_CoordHandle(GH, d == 0 ? "x" : d == 1 ? "y" : "z", "cart3d");
    Util_TableSetReal(h, GH->cctk_origin_space[d], "COMPMIN");
    Util_TableSetReal(h, GH->cctk_origin_space[d] + GH->cctk_delta_space[d] * (GH->cctk_gsh[d] - 1), "COMPMAX");
    Util_TableSetReal(h, GH->cctk_delta_space[d], "DELTA");
  }
  recovering = 1;
  if (rank == 0) { printf("INFO (IO): recovered iteration %d, time %.15g\n", GH->cctk_iteration, GH->cctk_time); fflush(stdout); }
  return 1;
}
