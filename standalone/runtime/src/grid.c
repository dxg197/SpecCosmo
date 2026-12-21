/* SpecCosmo standalone runtime: uniform grid driver.
 *  - z-slab MPI decomposition (aligned with the FFTW-MPI slab layout by default)
 *  - CartGrid3D-compatible coordinates
 *  - ghost-zone synchronisation incl. periodic boundaries (PeriodicCarpet semantics)
 *  - Boundary thorn API (flat/zero/static/none)
 *  - Slab_Transfer (CactusNumerical/Slab semantics, identity transposition)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include <fftw3-mpi.h>

#include "cctki_runtime.h"
#include "speccosmo_specderiv.h"
#include "cctki_params.h"
#include "Slab.h"
#include "CoordBase.h"
#include "util_Table.h"

cctki_grid CCTKi_grid;

#define P_CARPET cctki_par_carpet_
#define P_GRID cctki_par_cartgrid3d_
#define P_PER cctki_par_periodiccarpet_

static int coord_tables[3] = {-1, -1, -1};

/* ---------------------------------------------------------------- setup */
void CCTKi_GridSetup(cGH *GH) {
  cctki_grid *G = &CCTKi_grid;
  MPI_Comm_size(MPI_COMM_WORLD, &G->nprocs);
  MPI_Comm_rank(MPI_COMM_WORLD, &G->rank);
  int n[3] = {P_CARPET.global_nx, P_CARPET.global_ny, P_CARPET.global_nz};
  if (P_CARPET.global_nsize > 0) n[0] = n[1] = n[2] = P_CARPET.global_nsize;
  for (int d = 0; d < 3; d++) {
    G->gsh[d] = n[d];
    G->ng[d] = P_CARPET.ghost_size;
    if (G->gsh[d] < 2 * G->ng[d] + 1)
      CCTKi_Fatal("grid direction %d has %d points but needs more than 2*ghost_size=%d", d, G->gsh[d], 2 * G->ng[d]);
  }
  G->periodic[0] = P_PER.periodic || P_PER.periodic_x;
  G->periodic[1] = P_PER.periodic || P_PER.periodic_y;
  G->periodic[2] = P_PER.periodic || P_PER.periodic_z;
  G->reduce_include_boundary = P_CARPET.reduce_include_outer_boundary;

  ptrdiff_t Nx = G->gsh[0] - 2 * G->ng[0], Ny = G->gsh[1] - 2 * G->ng[1], Nz = G->gsh[2] - 2 * G->ng[2];
  int P = G->nprocs;
  G->zstart = calloc((size_t)P, sizeof(int));
  G->zcount = calloc((size_t)P, sizeof(int));

  /* The spectral routines store fields x-fastest (i + j*nx + k*nx*ny) and give FFTW the dimensions
   * as (nz, ny, nx), so FFTW distributes z, in the same slabs as computed here. */
  fftw_mpi_init();
  ptrdiff_t ln0 = 0, l0s = 0;
  ptrdiff_t alloc3 = fftw_mpi_local_size_3d(Nz, Ny, Nx, MPI_COMM_WORLD, &ln0, &l0s);
  (void)alloc3;
  int use_fftw = CCTK_Equals(P_CARPET.decomposition, "fftw-slab");
  if (use_fftw) {
    int mine[2] = {(int)l0s, (int)ln0};
    int *all = malloc(sizeof(int) * 2 * (size_t)P);
    MPI_Allgather(mine, 2, MPI_INT, all, 2, MPI_INT, MPI_COMM_WORLD);
    for (int r = 0; r < P; r++) {
      G->zstart[r] = all[2 * r];
      G->zcount[r] = all[2 * r + 1];
      if (G->zcount[r] <= 0) use_fftw = 0;
    }
    free(all);
  }
  if (!use_fftw) {
    int base = (int)(Nz / P), rem = (int)(Nz % P), s = 0;
    for (int r = 0; r < P; r++) {
      G->zstart[r] = s;
      G->zcount[r] = base + (r < rem ? 1 : 0);
      s += G->zcount[r];
    }
  }
  for (int r = 0; r < P; r++)
    if (G->zcount[r] <= 0)
      CCTKi_Fatal("too many MPI processes (%d) for %ld interior points in z; use at most %ld", P, (long)Nz, (long)Nz);

  int r = G->rank;
  GH->cctk_dim = 3;
  for (int d = 0; d < 3; d++) {
    GH->cctk_gsh[d] = G->gsh[d];
    GH->cctk_nghostzones[d] = G->ng[d];
    GH->cctk_levfac[d] = 1;
    GH->cctk_levoff[d] = 0;
    GH->cctk_levoffdenom[d] = 1;
  }
  GH->cctk_lsh[0] = G->gsh[0];
  GH->cctk_lsh[1] = G->gsh[1];
  GH->cctk_lsh[2] = G->zcount[r] + 2 * G->ng[2];
  GH->cctk_lbnd[0] = GH->cctk_lbnd[1] = 0;
  GH->cctk_lbnd[2] = G->zstart[r];
  for (int d = 0; d < 3; d++) {
    GH->cctk_ash[d] = GH->cctk_lsh[d];
    GH->cctk_ubnd[d] = GH->cctk_lbnd[d] + GH->cctk_lsh[d] - 1;
    GH->cctk_from[d] = 0;
    GH->cctk_to[d] = GH->cctk_lsh[d];
  }
  GH->cctk_bbox[0] = GH->cctk_bbox[1] = GH->cctk_bbox[2] = GH->cctk_bbox[3] = 1;
  GH->cctk_bbox[4] = (r == 0);
  GH->cctk_bbox[5] = (r == P - 1);
  GH->cctk_timefac = 1;
  GH->cctk_convlevel = 0;
  GH->cctk_convfac = 2;

  G->gf_npoints = (size_t)GH->cctk_lsh[0] * GH->cctk_lsh[1] * GH->cctk_lsh[2];
  /* The spectral routines reuse grid-function memory as FFTW-layout buffers
   * (interior points only, FFTW slab partition), so make sure every buffer
   * can hold the largest of these layouts. */
  size_t cap = G->gf_npoints;
  size_t c3 = (size_t)Nx * (size_t)Ny * (size_t)(ln0 > 0 ? ln0 : 0);
  if (c3 > cap) cap = c3;
  {
    ptrdiff_t n0, s0, n1, s1;
    ptrdiff_t a1 = fftw_mpi_local_size_1d(Nz, MPI_COMM_WORLD, FFTW_FORWARD, FFTW_ESTIMATE, &n0, &s0, &n1, &s1);
    (void)a1;
    ptrdiff_t m = n0 > n1 ? n0 : n1;
    size_t c1 = (size_t)Nx * (size_t)Ny * (size_t)(m > 0 ? m : 0);
    if (c1 > cap) cap = c1;
    ptrdiff_t ab = fftw_mpi_local_size_1d(Nz, MPI_COMM_WORLD, FFTW_BACKWARD, FFTW_ESTIMATE, &n0, &s0, &n1, &s1);
    (void)ab;
    m = n0 > n1 ? n0 : n1;
    c1 = (size_t)Nx * (size_t)Ny * (size_t)(m > 0 ? m : 0);
    if (c1 > cap) cap = c1;
  }
  G->gf_capacity = cap;

  if (r == 0) {
    printf("Grid: %d x %d x %d points (ghost size %d), periodic = (%s,%s,%s), %d MPI process%s, z-slabs of %d..%d interior planes%s\n",
           G->gsh[0], G->gsh[1], G->gsh[2], G->ng[0], G->periodic[0] ? "yes" : "no", G->periodic[1] ? "yes" : "no",
           G->periodic[2] ? "yes" : "no", P, P > 1 ? "es" : "", G->zcount[P - 1], G->zcount[0],
           use_fftw ? " (FFTW-aligned)" : "");
    fflush(stdout);
  }
}

/* ----------------------------------------------------------- coordinates */
void CCTKi_SetCoordinates(cGH *GH) {
  const char *type = P_GRID.type;
  double lo[3], dx[3];
  double xmin[3] = {P_GRID.xmin, P_GRID.ymin, P_GRID.zmin}, xmax[3] = {P_GRID.xmax, P_GRID.ymax, P_GRID.zmax};
  double sp[3] = {P_GRID.dx, P_GRID.dy, P_GRID.dz};
  for (int d = 0; d < 3; d++) {
    int n = GH->cctk_gsh[d];
    if (CCTK_Equals(type, "byrange")) {
      lo[d] = xmin[d];
      dx[d] = n > 1 ? (xmax[d] - xmin[d]) / (n - 1) : 0.0;
    } else if (CCTK_Equals(type, "box")) {
      lo[d] = -0.5;
      dx[d] = n > 1 ? 1.0 / (n - 1) : 0.0;
    } else { /* byspacing: centred on the origin */
      dx[d] = sp[d] > 0 ? sp[d] : P_GRID.dxyz;
      if (dx[d] <= 0) CCTKi_Fatal("grid::type = byspacing requires grid::dxyz or grid::d%c > 0", 'x' + d);
      lo[d] = -0.5 * dx[d] * (n - 1);
    }
    GH->cctk_origin_space[d] = lo[d];
    GH->cctk_delta_space[d] = dx[d];
    if (coord_tables[d] < 0) coord_tables[d] = Util_TableCreate(UTIL_TABLE_FLAGS_CASE_INSENSITIVE);
    Util_TableSetReal(coord_tables[d], lo[d], "COMPMIN");
    Util_TableSetReal(coord_tables[d], lo[d] + dx[d] * (n - 1), "COMPMAX");
    Util_TableSetReal(coord_tables[d], dx[d], "DELTA");
  }
  CCTK_REAL *x = CCTK_VarDataPtr(GH, 0, "grid::x"), *y = CCTK_VarDataPtr(GH, 0, "grid::y");
  CCTK_REAL *z = CCTK_VarDataPtr(GH, 0, "grid::z"), *rr = CCTK_VarDataPtr(GH, 0, "grid::r");
  for (int k = 0; k < GH->cctk_lsh[2]; k++)
    for (int j = 0; j < GH->cctk_lsh[1]; j++)
      for (int i = 0; i < GH->cctk_lsh[0]; i++) {
        size_t idx = (size_t)CCTK_GFINDEX3D(GH, i, j, k);
        x[idx] = lo[0] + dx[0] * (i + GH->cctk_lbnd[0]);
        y[idx] = lo[1] + dx[1] * (j + GH->cctk_lbnd[1]);
        z[idx] = lo[2] + dx[2] * (k + GH->cctk_lbnd[2]);
        rr[idx] = sqrt(x[idx] * x[idx] + y[idx] * y[idx] + z[idx] * z[idx]);
      }
}

CCTK_INT Coord_CoordHandle(const cGH *GH, const char *coordname, const char *systemname) {
  (void)GH; (void)systemname;
  if (!coordname) return -1;
  int d = -1;
  if (CCTK_Equals(coordname, "x")) d = 0;
  else if (CCTK_Equals(coordname, "y")) d = 1;
  else if (CCTK_Equals(coordname, "z")) d = 2;
  return d >= 0 ? coord_tables[d] : -1;
}

CCTK_INT Coord_SystemHandle(const cGH *GH, const char *systemname) { (void)GH; return CCTK_Equals(systemname, "cart3d") ? 0 : -1; }
int CCTK_CoordSystemHandle(const char *system) { return CCTK_Equals(system, "cart3d") ? 0 : -1; }

int CCTK_CoordRange(const cGH *GH, CCTK_REAL *lower, CCTK_REAL *upper, int dir, const char *name, const char *system) {
  int d = -1;
  if (dir > 0 && dir <= 3) d = dir - 1;
  else if (name) d = name[0] == 'x' || name[0] == 'X' ? 0 : name[0] == 'y' || name[0] == 'Y' ? 1 : name[0] == 'z' || name[0] == 'Z' ? 2 : -1;
  (void)GH; (void)system;
  if (d < 0 || coord_tables[d] < 0) return -1;
  Util_TableGetReal(coord_tables[d], lower, "COMPMIN");
  Util_TableGetReal(coord_tables[d], upper, "COMPMAX");
  return 0;
}

/* --------------------------------------------------------- owned points */
void CCTKi_OwnedRange(const cGH *GH, int imin[3], int imax[3]) {
  for (int d = 0; d < 3; d++) {
    imin[d] = GH->cctk_bbox[2 * d] ? 0 : GH->cctk_nghostzones[d];
    imax[d] = GH->cctk_lsh[d] - (GH->cctk_bbox[2 * d + 1] ? 0 : GH->cctk_nghostzones[d]);
  }
}

void CCTKi_ReductionRange(const cGH *GH, int imin[3], int imax[3]) {
  CCTKi_OwnedRange(GH, imin, imax);
  if (!CCTKi_grid.reduce_include_boundary) {
    for (int d = 0; d < 3; d++) {
      if (GH->cctk_bbox[2 * d]) imin[d] = GH->cctk_nghostzones[d];
      if (GH->cctk_bbox[2 * d + 1]) imax[d] = GH->cctk_lsh[d] - GH->cctk_nghostzones[d];
    }
  }
}

int CCTKi_IsOwnedPoint(const cGH *GH, int i, int j, int k) {
  int lo[3], hi[3], p[3] = {i, j, k};
  CCTKi_OwnedRange(GH, lo, hi);
  for (int d = 0; d < 3; d++) if (p[d] < lo[d] || p[d] >= hi[d]) return 0;
  return 1;
}

/* ------------------------------------------------------------------ sync */
typedef struct {
  int built;
  int nlocal;             /* local copies */
  int *lsrc, *ldst;       /* local plane indices */
  int *scount, *rcount;   /* planes per rank */
  int **splanes, **rplanes;
} zplan_t;
static zplan_t zplan;

static int owner_of_interior(int Iz) {
  for (int r = 0; r < CCTKi_grid.nprocs; r++)
    if (Iz >= CCTKi_grid.zstart[r] && Iz < CCTKi_grid.zstart[r] + CCTKi_grid.zcount[r]) return r;
  return -1;
}

/* ghost planes of rank q (global index), -1 terminated list into out */
static int ghost_planes_of(int q, int *gidx) {
  cctki_grid *G = &CCTKi_grid;
  int ng = G->ng[2], n = 0;
  int lb = G->zstart[q], lsh = G->zcount[q] + 2 * ng;
  for (int kz = 0; kz < ng; kz++) gidx[n++] = lb + kz;
  for (int kz = lsh - ng; kz < lsh; kz++) gidx[n++] = lb + kz;
  return n;
}

/* map a global z index to the interior index it should copy from (-1: physical boundary) */
static int source_interior(int Gz) {
  cctki_grid *G = &CCTKi_grid;
  int ng = G->ng[2], Nz = G->gsh[2] - 2 * ng;
  int Iz = Gz - ng;
  if (Iz >= 0 && Iz < Nz) return Iz;
  if (!G->periodic[2]) return -1;
  Iz = ((Iz % Nz) + Nz) % Nz;
  return Iz;
}

static void build_zplan(void) {
  cctki_grid *G = &CCTKi_grid;
  int P = G->nprocs, me = G->rank, ng = G->ng[2];
  zplan.scount = calloc((size_t)P, sizeof(int));
  zplan.rcount = calloc((size_t)P, sizeof(int));
  zplan.splanes = calloc((size_t)P, sizeof(int *));
  zplan.rplanes = calloc((size_t)P, sizeof(int *));
  zplan.lsrc = malloc(sizeof(int) * 2 * (size_t)ng + 1);
  zplan.ldst = malloc(sizeof(int) * 2 * (size_t)ng + 1);
  int *gidx = malloc(sizeof(int) * (2 * (size_t)ng + 1));
  for (int q = 0; q < P; q++) {
    zplan.splanes[q] = malloc(sizeof(int) * (2 * (size_t)ng + 1));
    zplan.rplanes[q] = malloc(sizeof(int) * (2 * (size_t)ng + 1));
  }
  /* what Iz receive */
  int n = ghost_planes_of(me, gidx);
  for (int t = 0; t < n; t++) {
    int Iz = source_interior(gidx[t]);
    if (Iz < 0) continue;
    int owner = owner_of_interior(Iz);
    int dstl = gidx[t] - G->zstart[me];
    if (owner == me) {
      zplan.lsrc[zplan.nlocal] = Iz + ng - G->zstart[me];
      zplan.ldst[zplan.nlocal] = dstl;
      zplan.nlocal++;
    } else {
      zplan.rplanes[owner][zplan.rcount[owner]++] = dstl;
    }
  }
  /* what Iz send (same ordering as the receiver's loop) */
  for (int q = 0; q < P; q++) {
    if (q == me) continue;
    int m = ghost_planes_of(q, gidx);
    for (int t = 0; t < m; t++) {
      int Iz = source_interior(gidx[t]);
      if (Iz < 0) continue;
      if (owner_of_interior(Iz) == me) zplan.splanes[q][zplan.scount[q]++] = Iz + ng - G->zstart[me];
    }
  }
  free(gidx);
  zplan.built = 1;
}

static void wrap_xy(const cGH *GH, CCTK_REAL *v) {
  cctki_grid *G = &CCTKi_grid;
  int nx = GH->cctk_lsh[0], ny = GH->cctk_lsh[1], nz = GH->cctk_lsh[2];
  if (G->periodic[0]) {
    int ng = G->ng[0], N = nx - 2 * ng;
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ny; j++) {
        CCTK_REAL *row = v + (size_t)nx * (j + (size_t)ny * k);
        for (int i = 0; i < ng; i++) {
          row[i] = row[i + N];
          row[nx - 1 - i] = row[nx - 1 - i - N];
        }
      }
  }
  if (G->periodic[1]) {
    int ng = G->ng[1], N = ny - 2 * ng;
    for (int k = 0; k < nz; k++)
      for (int j = 0; j < ng; j++) {
        CCTK_REAL *base = v + (size_t)nx * ny * k;
        memcpy(base + (size_t)nx * j, base + (size_t)nx * (j + N), sizeof(CCTK_REAL) * nx);
        memcpy(base + (size_t)nx * (ny - 1 - j), base + (size_t)nx * (ny - 1 - j - N), sizeof(CCTK_REAL) * nx);
      }
  }
}

void CCTKi_SyncGroups(const cGH *GH, int n, const int *gids) {
  cctki_grid *G = &CCTKi_grid;
  if (!zplan.built) build_zplan();
  /* collect REAL grid functions with storage */
  int nv = 0;
  for (int i = 0; i < n; i++) {
    cctki_group *g = &CCTKi_groups[gids[i]];
    if (g->gtype == CCTK_GF && g->vartype == CCTK_VARIABLE_REAL && g->ntl_active > 0) nv += g->nvars;
  }
  if (!nv) return;
  CCTK_REAL **vars = malloc(sizeof(CCTK_REAL *) * (size_t)nv);
  nv = 0;
  for (int i = 0; i < n; i++) {
    cctki_group *g = &CCTKi_groups[gids[i]];
    if (g->gtype == CCTK_GF && g->vartype == CCTK_VARIABLE_REAL && g->ntl_active > 0)
      for (int k = 0; k < g->nvars; k++) vars[nv++] = CCTKi_VarPtr(g->firstvar + k, 0);
  }
  size_t plane = (size_t)GH->cctk_lsh[0] * GH->cctk_lsh[1];
#ifdef SPECCOSMO_CUDA
  if (CCTKi_gpu_physics && G->nprocs == 1) { /* the same copies, on the GPU */
    if (!scgpu_sync(vars, nv, GH->cctk_lsh[0], GH->cctk_lsh[1], GH->cctk_lsh[2], G->periodic[0], G->ng[0],
                    G->periodic[1], G->ng[1], zplan.ldst, zplan.lsrc, zplan.nlocal))
      CCTKi_Fatal("synchronization on the GPU failed");
    free(vars);
    return;
  }
#endif
  for (int v = 0; v < nv; v++) wrap_xy(GH, vars[v]);
  /* local z copies */
  for (int t = 0; t < zplan.nlocal; t++)
    for (int v = 0; v < nv; v++)
      memcpy(vars[v] + plane * zplan.ldst[t], vars[v] + plane * zplan.lsrc[t], sizeof(CCTK_REAL) * plane);
  if (G->nprocs > 1) {
    int P = G->nprocs;
    int *sc = malloc(sizeof(int) * P), *rc = malloc(sizeof(int) * P), *sd = malloc(sizeof(int) * P), *rd = malloc(sizeof(int) * P);
    size_t stot = 0, rtot = 0;
    for (int q = 0; q < P; q++) {
      sc[q] = (int)(zplan.scount[q] * plane * nv);
      rc[q] = (int)(zplan.rcount[q] * plane * nv);
      sd[q] = (int)stot;
      rd[q] = (int)rtot;
      stot += (size_t)sc[q];
      rtot += (size_t)rc[q];
    }
    CCTK_REAL *sb = malloc(sizeof(CCTK_REAL) * (stot + 1)), *rb = malloc(sizeof(CCTK_REAL) * (rtot + 1));
    for (int q = 0; q < P; q++) {
      CCTK_REAL *p = sb + sd[q];
      for (int t = 0; t < zplan.scount[q]; t++)
        for (int v = 0; v < nv; v++, p += plane) memcpy(p, vars[v] + plane * zplan.splanes[q][t], sizeof(CCTK_REAL) * plane);
    }
    MPI_Alltoallv(sb, sc, sd, MPI_DOUBLE, rb, rc, rd, MPI_DOUBLE, MPI_COMM_WORLD);
    for (int q = 0; q < P; q++) {
      CCTK_REAL *p = rb + rd[q];
      for (int t = 0; t < zplan.rcount[q]; t++)
        for (int v = 0; v < nv; v++, p += plane) memcpy(vars[v] + plane * zplan.rplanes[q][t], p, sizeof(CCTK_REAL) * plane);
    }
    free(sb); free(rb); free(sc); free(rc); free(sd); free(rd);
  }
  free(vars);
}

int CCTK_SyncGroupsI(const cGH *GH, int n, const int *groups) {
  CCTKi_SyncGroups(GH, n, groups);
  return n;
}
int CCTK_SyncGroupI(const cGH *GH, int gi) { return gi >= 0 ? CCTK_SyncGroupsI(GH, 1, &gi) : -1; }
int CCTK_SyncGroup(const cGH *GH, const char *group) { return CCTK_SyncGroupI(GH, CCTK_GroupIndex(group)); }
int CCTK_SyncGroupWithVarI(const cGH *GH, int vi) { return CCTK_SyncGroupI(GH, CCTK_GroupIndexFromVarI(vi)); }
int CCTK_SyncGroupWithVar(const cGH *GH, const char *var) { return CCTK_SyncGroupWithVarI(GH, CCTK_VarIndex(var)); }

/* ------------------------------------------------------------ boundaries */
typedef struct { int vi; int faces; int width; int table; char *bc; } bcsel;
static bcsel *sels = NULL;
static int nsel = 0, capsel = 0;

static int select_var(int vi, int faces, int width, int table, const char *bc) {
  if (vi < 0) return -1;
  for (int i = 0; i < nsel; i++)
    if (sels[i].vi == vi) return -3; /* already selected (as in Boundary thorn) */
  if (nsel == capsel) {
    capsel = capsel ? 2 * capsel : 256;
    sels = realloc(sels, sizeof(bcsel) * (size_t)capsel);
  }
  sels[nsel].vi = vi;
  sels[nsel].faces = faces;
  sels[nsel].width = width;
  sels[nsel].table = table;
  sels[nsel].bc = CCTKi_Strdup(bc);
  nsel++;
  return 0;
}

static int check_bc_name(const char *bc) {
  static const char *ok[] = {"none", "flat", "zero", "static", "scalar", NULL};
  for (int i = 0; ok[i]; i++) if (CCTK_Equals(bc, ok[i])) return 0;
  CCTK_VWarn(0, __LINE__, __FILE__, "Boundary",
             "boundary condition '%s' is not supported by the standalone driver (supported: none, flat, zero, static, scalar)", bc);
  return -1;
}

CCTK_INT Boundary_SelectVarForBCI(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT width, CCTK_INT table,
                                  CCTK_INT vi, CCTK_STRING bc) {
  (void)GH;
  if (check_bc_name(bc)) return -1;
  int r = select_var(vi, faces, width, table, bc);
  return r == -3 ? 0 : r;
}

CCTK_INT Boundary_SelectVarForBC(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT width, CCTK_INT table,
                                 CCTK_STRING var, CCTK_STRING bc) {
  return Boundary_SelectVarForBCI(GH, faces, width, table, CCTK_VarIndex(var), bc);
}

CCTK_INT Boundary_SelectGroupForBCI(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT width, CCTK_INT table,
                                    CCTK_INT gi, CCTK_STRING bc) {
  if (gi < 0) return -1;
  if (check_bc_name(bc)) return -1;
  for (int k = 0; k < CCTKi_groups[gi].nvars; k++) select_var(CCTKi_groups[gi].firstvar + k, faces, width, table, bc);
  (void)GH;
  return 0;
}

CCTK_INT Boundary_SelectGroupForBC(CCTK_POINTER_TO_CONST GH, CCTK_INT faces, CCTK_INT width, CCTK_INT table,
                                   CCTK_STRING group, CCTK_STRING bc) {
  int gi = CCTK_GroupIndex(group);
  if (gi < 0) {
    CCTK_VWarn(1, __LINE__, __FILE__, "Boundary", "Boundary_SelectGroupForBC: unknown group %s", group);
    return -1;
  }
  return Boundary_SelectGroupForBCI(GH, faces, width, table, gi, bc);
}

static void apply_one(cGH *GH, const bcsel *s) {
  if (CCTK_Equals(s->bc, "none")) return;
  int gi = CCTK_GroupIndexFromVarI(s->vi);
  if (CCTKi_groups[gi].gtype != CCTK_GF || CCTKi_groups[gi].vartype != CCTK_VARIABLE_REAL) return;
  CCTK_REAL *v = CCTKi_VarPtr(s->vi, 0);
  CCTK_REAL *vp = (CCTK_Equals(s->bc, "static")) ? CCTKi_VarPtr(s->vi, 1) : NULL;
  if (!v) return;
  int zero = CCTK_Equals(s->bc, "zero") || CCTK_Equals(s->bc, "scalar");
  CCTK_REAL scalarval = 0.0;
  if (CCTK_Equals(s->bc, "scalar") && s->table >= 0) Util_TableGetReal(s->table, &scalarval, "SCALAR");
  int lsh[3] = {GH->cctk_lsh[0], GH->cctk_lsh[1], GH->cctk_lsh[2]};
  for (int d = 0; d < 3; d++) {
    if (CCTKi_grid.periodic[d]) continue;
    int w = s->width >= 0 ? s->width : GH->cctk_nghostzones[d];
    for (int face = 0; face < 2; face++) {
      if (!GH->cctk_bbox[2 * d + face]) continue;
      if (s->faces != CCTK_ALL_FACES && !(s->faces & (1 << (2 * d + face)))) continue;
      for (int b = 0; b < w; b++) {
        int dst = face == 0 ? b : lsh[d] - 1 - b;
        int src = face == 0 ? w : lsh[d] - 1 - w;
        int a1 = (d + 1) % 3, a2 = (d + 2) % 3;
        for (int p2 = 0; p2 < lsh[a2]; p2++)
          for (int p1 = 0; p1 < lsh[a1]; p1++) {
            int id[3], is[3];
            id[d] = dst; is[d] = src;
            id[a1] = is[a1] = p1;
            id[a2] = is[a2] = p2;
            size_t di = (size_t)CCTK_GFINDEX3D(GH, id[0], id[1], id[2]);
            size_t si = (size_t)CCTK_GFINDEX3D(GH, is[0], is[1], is[2]);
            if (zero) v[di] = scalarval;
            else if (vp) v[di] = vp[di];
            else v[di] = v[si];
          }
      }
    }
  }
}

void CCTKi_BoundaryApply(cGH *GH) {
  for (int i = 0; i < nsel; i++) apply_one(GH, &sels[i]);
}

void CCTKi_BoundaryClear(void) {
  for (int i = 0; i < nsel; i++) free(sels[i].bc);
  nsel = 0;
}

/* --------------------------------------------------------- Slab_Transfer */
typedef struct { int lo[3], hi[3]; } box3;

static int box_empty(const box3 *b) {
  for (int d = 0; d < 3; d++) if (b->hi[d] <= b->lo[d]) return 1;
  return 0;
}

static box3 box_isect(const box3 *a, const box3 *b) {
  box3 r;
  for (int d = 0; d < 3; d++) {
    r.lo[d] = a->lo[d] > b->lo[d] ? a->lo[d] : b->lo[d];
    r.hi[d] = a->hi[d] < b->hi[d] ? a->hi[d] : b->hi[d];
  }
  return r;
}

static size_t box_size(const box3 *b) {
  if (box_empty(b)) return 0;
  return (size_t)(b->hi[0] - b->lo[0]) * (size_t)(b->hi[1] - b->lo[1]) * (size_t)(b->hi[2] - b->lo[2]);
}

int Slab_Transfer(cGH const *cctkGH, int dim, struct xferinfo const *xi, int options, int srctype,
                  void const *srcptr, int dsttype, void *dstptr) {
  (void)cctkGH; (void)options;
  if (dim != 3) CCTKi_Fatal("Slab_Transfer: only dim=3 is supported");
  if (srctype != CCTK_VARIABLE_REAL || dsttype != CCTK_VARIABLE_REAL)
    CCTKi_Fatal("Slab_Transfer: only CCTK_VARIABLE_REAL is supported");
  box3 own, want;   /* in slab ("t") coordinates */
  int sstride[3], dstride[3];
  for (int d = 0; d < 3; d++) {
    const struct slabinfo *s = &xi[d].src, *t = &xi[d].dst;
    if (xi[d].xpose != d || xi[d].flip || s->str != 1 || t->str != 1 || s->len != t->len)
      CCTKi_Fatal("Slab_Transfer: only identity transfers (no transpose/flip/stride) are supported");
    int slo = s->lbnd + (s->lbbox ? 0 : s->nghostzones);
    int shi = s->lbnd + s->lsh - (s->ubbox ? 0 : s->nghostzones);
    own.lo[d] = slo - s->off;
    own.hi[d] = shi - s->off;
    if (own.lo[d] < 0) own.lo[d] = 0;
    if (own.hi[d] > s->len) own.hi[d] = s->len;
    want.lo[d] = t->lbnd - t->off;
    want.hi[d] = t->lbnd + t->lsh - t->off;
    if (want.lo[d] < 0) want.lo[d] = 0;
    if (want.hi[d] > t->len) want.hi[d] = t->len;
  }
  sstride[0] = 1; sstride[1] = xi[0].src.ash; sstride[2] = xi[0].src.ash * xi[1].src.ash;
  dstride[0] = 1; dstride[1] = xi[0].dst.ash; dstride[2] = xi[0].dst.ash * xi[1].dst.ash;
  int P = CCTKi_grid.nprocs, me = CCTKi_grid.rank;
  int mine[12];
  for (int d = 0; d < 3; d++) {
    mine[d] = own.lo[d]; mine[3 + d] = own.hi[d];
    mine[6 + d] = want.lo[d]; mine[9 + d] = want.hi[d];
  }
  int *all = malloc(sizeof(int) * 12 * (size_t)P);
  if (P > 1) MPI_Allgather(mine, 12, MPI_INT, all, 12, MPI_INT, MPI_COMM_WORLD);
  else memcpy(all, mine, sizeof mine);
  int *sc = calloc((size_t)P, sizeof(int)), *rc = calloc((size_t)P, sizeof(int));
  int *sd = calloc((size_t)P, sizeof(int)), *rd = calloc((size_t)P, sizeof(int));
  box3 *sbox = malloc(sizeof(box3) * (size_t)P), *rbox = malloc(sizeof(box3) * (size_t)P);
  size_t stot = 0, rtot = 0;
  for (int q = 0; q < P; q++) {
    box3 qown, qwant;
    for (int d = 0; d < 3; d++) {
      qown.lo[d] = all[12 * q + d]; qown.hi[d] = all[12 * q + 3 + d];
      qwant.lo[d] = all[12 * q + 6 + d]; qwant.hi[d] = all[12 * q + 9 + d];
    }
    sbox[q] = box_isect(&own, &qwant);
    rbox[q] = box_isect(&qown, &want);
    sc[q] = (int)box_size(&sbox[q]);
    rc[q] = (int)box_size(&rbox[q]);
    sd[q] = (int)stot; rd[q] = (int)rtot;
    stot += (size_t)sc[q]; rtot += (size_t)rc[q];
  }
  CCTK_REAL *sb = malloc(sizeof(CCTK_REAL) * (stot + 1)), *rb = malloc(sizeof(CCTK_REAL) * (rtot + 1));
  const CCTK_REAL *src = srcptr;
  CCTK_REAL *dst = dstptr;
  for (int q = 0; q < P; q++) {
    if (!sc[q]) continue;
    CCTK_REAL *p = sb + sd[q];
    box3 *b = &sbox[q];
    for (int k = b->lo[2]; k < b->hi[2]; k++)
      for (int j = b->lo[1]; j < b->hi[1]; j++) {
        size_t base = (size_t)(j + xi[1].src.off - xi[1].src.lbnd) * sstride[1] +
                      (size_t)(k + xi[2].src.off - xi[2].src.lbnd) * sstride[2];
        for (int i = b->lo[0]; i < b->hi[0]; i++) *p++ = src[base + (size_t)(i + xi[0].src.off - xi[0].src.lbnd)];
      }
  }
  if (P > 1) MPI_Alltoallv(sb, sc, sd, MPI_DOUBLE, rb, rc, rd, MPI_DOUBLE, MPI_COMM_WORLD);
  else memcpy(rb, sb, sizeof(CCTK_REAL) * stot);
  for (int q = 0; q < P; q++) {
    if (!rc[q]) continue;
    const CCTK_REAL *p = rb + rd[q];
    box3 *b = &rbox[q];
    for (int k = b->lo[2]; k < b->hi[2]; k++)
      for (int j = b->lo[1]; j < b->hi[1]; j++) {
        size_t base = (size_t)(j + xi[1].dst.off - xi[1].dst.lbnd) * dstride[1] +
                      (size_t)(k + xi[2].dst.off - xi[2].dst.lbnd) * dstride[2];
        for (int i = b->lo[0]; i < b->hi[0]; i++) dst[base + (size_t)(i + xi[0].dst.off - xi[0].dst.lbnd)] = *p++;
      }
  }
  (void)me;
  free(all); free(sc); free(rc); free(sd); free(rd); free(sbox); free(rbox); free(sb); free(rb);
  return 0;
}

int Slab_MultiTransfer(cGH const *cctkGH, int dim, struct xferinfo const *xferinfo, int options, int nvars,
                       int const *srctypes, void const *const *srcptrs, int const *dsttypes, void *const *dstptrs) {
  for (int v = 0; v < nvars; v++)
    Slab_Transfer(cctkGH, dim, xferinfo, options, srctypes[v], srcptrs[v], dsttypes[v], dstptrs[v]);
  return 0;
}
