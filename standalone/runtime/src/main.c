/* SpecCosmo standalone driver: program entry, Cactus/Carpet bin sequence,
 * time stepping, termination, and built-in infrastructure routines. */
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>
#include <execinfo.h>
#include <mpi.h>

#include "cctki_runtime.h"
#include "cctki_params.h"

#ifndef SPECCOSMO_MPIEXEC
#define SPECCOSMO_MPIEXEC "mpirun"
#endif
#ifndef SPECCOSMO_VERSION
#define SPECCOSMO_VERSION "dev"
#endif

int CCTKi_terminate_flag = 0;
static int nan_stop = 0; /* NaNChecker asked to terminate: keep the last good checkpoint */
static volatile sig_atomic_t got_signal = 0;
static double t_start = 0;

double CCTKi_WallTime(void) { return MPI_Wtime(); }
CCTK_REAL CCTK_RunTime(void) { return (CCTK_REAL)(MPI_Wtime() - t_start); }

int CCTK_TerminateNext(const cGH *GH) { (void)GH; CCTKi_terminate_flag = 1; return 0; }
int CCTK_Exit(const cGH *GH, int retval) { (void)GH; CCTKi_Shutdown(retval); }
int CCTK_Abort(const cGH *GH, int retval) { (void)GH; MPI_Abort(MPI_COMM_WORLD, retval); exit(retval); }

void CCTKi_Shutdown(int code) {
  fflush(stdout);
  fflush(stderr);
  MPI_Finalize();
  exit(code);
}

static void on_signal(int sig) { (void)sig; got_signal = 1; }

/* print a backtrace from whichever rank crashes, then abort the whole job */
static void on_crash(int sig) {
  char buf[128];
  int r = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &r);
  int n = snprintf(buf, sizeof buf, "\nspeccosmo: rank %d received signal %d (%s); backtrace:\n", r, sig,
                   sig == SIGSEGV ? "segmentation fault" : sig == SIGBUS ? "bus error" : sig == SIGFPE ? "floating point exception"
                   : sig == SIGILL ? "illegal instruction" : sig == SIGTRAP ? "trap" : "abort");
  (void)!write(2, buf, (size_t)n);
  void *frames[64];
  int nf = backtrace(frames, 64);
  backtrace_symbols_fd(frames, nf, 2);
  signal(sig, SIG_DFL);
  raise(sig);
}

/* ------------------------------------------------------------- builtins */
static void B_SetCoordinates(cGH *const GH) { CCTKi_SetCoordinates(GH); }

static void B_TimeInitialise(cGH *const GH) {
  if (CCTK_Equals(cctki_par_time_.timestep_method, "given")) {
    GH->cctk_delta_time = cctki_par_time_.timestep;
  } else {
    double m = HUGE_VAL;
    for (int d = 0; d < GH->cctk_dim; d++)
      if (GH->cctk_delta_space[d] > 0 && GH->cctk_delta_space[d] < m) m = GH->cctk_delta_space[d];
    GH->cctk_delta_time = cctki_par_time_.dtfac * m;
  }
  if (CCTKi_MyProc() == 0) printf("INFO (Time): Timestep set to %.15g\n", GH->cctk_delta_time);
}

static void B_ApplyPhysicalBCs(cGH *const GH) { CCTKi_BoundaryApply(GH); }
static void B_ClearSelection(cGH *const GH) { (void)GH; CCTKi_BoundaryClear(); }

void CCTKi_NaNCheckRoutine(cGH *const GH) {
  const struct cctki_par_nanchecker__t *p = &cctki_par_nanchecker_;
  if (p->check_every <= 0 || GH->cctk_iteration < p->check_after) return;
  if (GH->cctk_iteration % p->check_every) return;
  CheckVarsForNaN(GH, p->report_max, p->check_vars, p->check_for, p->action_if_found);
}

CCTK_INT CheckVarsForNaN(CCTK_POINTER_TO_CONST cctkGH, CCTK_INT report_max, CCTK_STRING vars, CCTK_STRING check_for,
                         CCTK_STRING action_if_found) {
  const cGH *GH = cctkGH;
  int vis[CCTKI_MAX_VARS], nvi = 0;
  CCTKi_ResolveVarOrGroupList(vars, vis, &nvi, CCTKI_MAX_VARS);
  int want_nan = !CCTK_Equals(check_for, "Inf"), want_inf = !CCTK_Equals(check_for, "NaN");
  long total = 0;
  for (int v = 0; v < nvi; v++) {
    int vi = vis[v], gi = CCTK_GroupIndexFromVarI(vi);
    if (CCTKi_groups[gi].vartype != CCTK_VARIABLE_REAL) continue;
    CCTK_REAL *d = CCTKi_VarPtr(vi, 0);
    if (!d) continue;
    long found = 0;
    if (CCTKi_groups[gi].gtype == CCTK_GF) {
      int lo[3], hi[3];
      CCTKi_OwnedRange(GH, lo, hi);
      for (int k = lo[2]; k < hi[2]; k++)
        for (int j = lo[1]; j < hi[1]; j++)
          for (int i = lo[0]; i < hi[0]; i++) {
            double x = d[CCTK_GFINDEX3D(GH, i, j, k)];
            if ((want_nan && isnan(x)) || (want_inf && isinf(x))) {
              if (report_max < 0 || found < report_max)
                fprintf(stderr, "NaNChecker: %s = %g at (%d,%d,%d), iteration %d, time %g\n", CCTKi_vars[vi].fullname, x,
                        i + GH->cctk_lbnd[0], j + GH->cctk_lbnd[1], k + GH->cctk_lbnd[2], GH->cctk_iteration, GH->cctk_time);
              found++;
            }
          }
    } else if (CCTKi_MyProc() == 0) {
      double x = d[0];
      if ((want_nan && isnan(x)) || (want_inf && isinf(x))) {
        fprintf(stderr, "NaNChecker: %s = %g at iteration %d\n", CCTKi_vars[vi].fullname, x, GH->cctk_iteration);
        found++;
      }
    }
    total += found;
  }
  long gtotal = 0;
  MPI_Allreduce(&total, &gtotal, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (gtotal > 0) {
    if (CCTKi_MyProc() == 0)
      fprintf(stderr, "NaNChecker: found %ld NaN/Inf values at iteration %d (action: %s)\n", gtotal, GH->cctk_iteration,
              action_if_found ? action_if_found : "just warn");
    if (action_if_found && CCTK_Equals(action_if_found, "abort")) {
      fflush(stderr);
      MPI_Abort(MPI_COMM_WORLD, 2);
    }
    if (action_if_found && CCTK_Equals(action_if_found, "terminate")) CCTKi_terminate_flag = nan_stop = 1;
  }
  return (CCTK_INT)gtotal;
}

void CCTKi_BuiltinSchedule(const char *thorn) {
  static const char *none[] = {NULL};
  static const int noint[] = {-1};
  if (CCTK_Equals(thorn, "Boundary")) {
    static const char *after[] = {"Boundary_ApplyPhysicalBCs", NULL};
    CCTKi_ScheduleItem(0, "Boundary_ApplyPhysicalBCs", "Boundary_ApplyPhysicalBCs", 0, "ApplyBCs", none, none, none,
                       none, none, noint, noint, "C", B_ApplyPhysicalBCs, "Apply all requested local physical boundary conditions");
    CCTKi_ScheduleItem(0, "Boundary_ClearSelection", "Boundary_ClearSelection", 0, "ApplyBCs", none, after, none, none,
                       none, noint, noint, "C", B_ClearSelection, "Unselect all grid variables for boundary conditions");
  } else if (CCTK_Equals(thorn, "CartGrid3D")) {
    CCTKi_ScheduleItem(0, "CartGrid3D_SetCoordinates", "CartGrid3D_SetCoordinates", 1, "BASEGRID", none, none, none,
                       none, none, noint, noint, "C", B_SetCoordinates, "Set up Cartesian coordinates");
  } else if (CCTK_Equals(thorn, "Time")) {
    CCTKi_ScheduleItem(0, "Time_Initialise", "Time_Initialise", 1, "BASEGRID", none, none, none, none, none, noint,
                       noint, "C", B_TimeInitialise, "Set the initial time step");
  } else if (CCTK_Equals(thorn, "NaNChecker")) {
    CCTKi_ScheduleItem(0, "NaNChecker_NaNCheck", "NaNChecker_NaNCheck", 1, "POSTSTEP", none, none, none, none, none,
                       noint, noint, "C", CCTKi_NaNCheckRoutine, "Check for NaNs and count them");
  }
}

/* ----------------------------------------------------------- termination */
static int should_terminate(const cGH *GH) {
  const struct cctki_par_cactus__t *c = &cctki_par_cactus_;
  int it_done = GH->cctk_iteration >= c->cctk_itlast;
  double dt = GH->cctk_delta_time;
  int time_done = dt >= 0 ? GH->cctk_time >= c->cctk_final_time - 1.0e-8 * fabs(dt)
                          : GH->cctk_time <= c->cctk_final_time + 1.0e-8 * fabs(dt);
  int run_done = c->max_runtime > 0 && (MPI_Wtime() - t_start) / 60.0 >= c->max_runtime;
  /* In the combined modes a criterion that was not set does not take part: cctk_final_time at or
   * before the initial time (its default, -1) or max_runtime = 0. Otherwise terminate = "any" with
   * the default final time stopped every run at iteration 0. */
  int time_set = dt >= 0 ? c->cctk_final_time > c->cctk_initial_time : c->cctk_final_time < c->cctk_initial_time;
  int run_set = c->max_runtime > 0;
  int r;
  const char *t = c->terminate;
  if (CCTK_Equals(t, "never")) r = 0;
  else if (CCTK_Equals(t, "iteration")) r = it_done;
  else if (CCTK_Equals(t, "time")) r = time_done;
  else if (CCTK_Equals(t, "runtime")) r = run_done;
  else if (CCTK_Equals(t, "any")) r = it_done || (time_set && time_done) || run_done;
  else if (CCTK_Equals(t, "either")) r = it_done || (time_set && time_done);
  else if (CCTK_Equals(t, "all")) r = it_done && (!time_set || time_done) && (!run_set || run_done);
  else r = it_done && (!time_set || time_done); /* both */
  /* graceful stop: signal, STOP file in the output directory, or a physics/NaN request */
  int ext = CCTKi_terminate_flag || got_signal;
  if (CCTKi_MyProc() == 0) {
    char fn[4096];
    snprintf(fn, sizeof fn, "%s/STOP", CCTKi_OutDir());
    if (access(fn, F_OK) == 0) {
      ext = 1;
      printf("INFO (driver): found %s - stopping gracefully\n", fn);
      unlink(fn);
    }
  }
  int local = r || ext, global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  return global;
}

/* ------------------------------------------------------------------ main */
static void usage(const char *prog) {
  printf("SpecCosmo %s - GRMHD simulations of the early universe (standalone build)\n\n", SPECCOSMO_VERSION);
  printf("Usage: %s [options] <parameter file>\n\n", prog);
  printf("Options:\n");
  printf("  -h, --help            show this help\n");
  printf("  -v, --version         print the version\n");
  printf("  --check               read and validate the parameter file, print the schedule, then exit\n");
  printf("  --write-params FILE   write all effective parameter values to FILE and exit\n");
  printf("  --strict              treat unknown parameters as errors (default: warn and ignore)\n");
  printf("  -r, --redirect        write stdout of every MPI rank to <out_dir>/speccosmo.<rank>.out\n");
  printf("\nRun in parallel with e.g.:  mpirun -np 8 %s run.par\n", prog);
  printf("Stop a run gracefully by creating the file <out_dir>/STOP (or sending SIGTERM).\n");
}

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  t_start = MPI_Wtime();
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  const char *parfile = NULL, *write_params = NULL;
  int check_only = 0, redirect = 0;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) { if (!rank) usage(argv[0]); CCTKi_Shutdown(0); }
    else if (!strcmp(argv[i], "-v") || !strcmp(argv[i], "--version")) { if (!rank) printf("SpecCosmo %s\n", SPECCOSMO_VERSION); CCTKi_Shutdown(0); }
    else if (!strcmp(argv[i], "--check")) check_only = 1;
    else if (!strcmp(argv[i], "--write-params") && i + 1 < argc) write_params = argv[++i];
    else if (!strcmp(argv[i], "-r") || !strcmp(argv[i], "--redirect")) redirect = 1;
    else if (!strcmp(argv[i], "--strict")) setenv("SPECCOSMO_STRICT_PARAMS", "1", 1);
    else if (argv[i][0] == '-' && argv[i][1]) { if (!rank) fprintf(stderr, "unknown option %s\n", argv[i]); CCTKi_Shutdown(1); }
    else parfile = argv[i];
  }
  if (!parfile) { if (!rank) usage(argv[0]); CCTKi_Shutdown(1); }
  /* Started by an mpirun from a different MPI library than the one we were built
   * with? Then every process believes it is rank 0 of 1 and they would all write
   * the same files. Detect the common launchers' environment and stop. */
  if (nprocs == 1) {
    static const char *envs[] = {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMIX_SIZE", "MPI_LOCALNRANKS", "SLURM_NTASKS",
                                 "MV2_COMM_WORLD_SIZE", NULL};
    for (int e = 0; envs[e]; e++) {
      const char *v = getenv(envs[e]);
      if (v && atoi(v) > 1 && !(e == 4 && getenv("SLURM_STEP_ID") == NULL)) {
        fprintf(stderr, "speccosmo: error: launched as one of %s processes (%s), but MPI reports a single process.\n"
                        "This happens when mpirun/mpiexec belongs to a different MPI installation than the one\n"
                        "speccosmo was built with. Use the launcher of the same MPI (built with: %s).\n",
                v, envs[e], SPECCOSMO_MPIEXEC);
        MPI_Abort(MPI_COMM_WORLD, 3);
      }
    }
  }
  if (rank > 0 && !redirect) (void)!freopen("/dev/null", "w", stdout);
  signal(SIGTERM, on_signal);
  signal(SIGINT, on_signal);
  signal(SIGUSR1, on_signal);
  if (!getenv("SPECCOSMO_NO_CRASH_HANDLER")) {
    signal(SIGSEGV, on_crash);
    signal(SIGBUS, on_crash);
    signal(SIGFPE, on_crash);
    signal(SIGILL, on_crash);
    signal(SIGTRAP, on_crash);
  }

  if (rank == 0) {
    printf("================================================================================\n");
    printf(" SpecCosmo %s  -  General relativistic MHD of the early universe\n", SPECCOSMO_VERSION);
    printf(" Standalone build (no Cactus required). Parameter file: %s\n", parfile);
    printf(" MPI processes: %d\n", nprocs);
    printf("================================================================================\n");
    fflush(stdout);
  }

  /* parameters */
  CCTKi_ParamsSetDefaults();
  int errors = CCTKi_ParamsReadFile(parfile);
  if (errors) CCTKi_Fatal("%d error(s) in parameter file %s", errors, parfile);
  CCTKi_ParamsFinalize();
  if (write_params) {
    if (!rank) CCTKi_ParamsWrite(write_params);
    CCTKi_Shutdown(0);
  }

  /* grid hierarchy (in GPU managed memory when the physics runs on the GPU: loops read it) */
  CCTKi_ChooseGpuPhysics(nprocs);
  cGH *GH = CCTKi_DataAlloc(sizeof(cGH));
  if (!GH) CCTKi_Fatal("out of memory");
  memset(GH, 0, sizeof(cGH));
  CCTKi_GH = GH;
  for (const cctki_thorn_desc *t = CCTKi_thorn_table; t->thorn; t++) t->groups();
  CCTKi_FinishGroupRegistration();
  GH->data = calloc((size_t)CCTKi_nvars + 1, sizeof(void **));
  CCTKi_GridSetup(GH);
  GH->cctk_time = cctki_par_cactus_.cctk_initial_time;
  GH->cctk_iteration = 0;

  if (redirect) {
    CCTKi_IOInit(GH);
    char fn[4096];
    snprintf(fn, sizeof fn, "%s/speccosmo.%d.out", CCTKi_OutDir(), rank);
    (void)!freopen(fn, "w", stdout);
  }

  /* schedule */
  for (const cctki_thorn_desc *t = CCTKi_thorn_table; t->thorn; t++) {
    CCTKi_ScheduleSetThorn(t->thorn, t->impl);
    t->schedule();
    CCTKi_BuiltinSchedule(t->thorn);
  }
  CCTKi_ScheduleFinalize();
  if (rank == 0 && (cctki_par_cactus_.cctk_show_schedule || check_only)) CCTKi_SchedulePrint();
  if (check_only) {
    if (!rank) printf("Parameter file %s is valid.\n", parfile);
    CCTKi_Shutdown(0);
  }

  CCTKi_IOInit(GH);

  CCTKi_ScheduleTraverse("STARTUP", GH);
  CCTKi_ScheduleTraverse("WRAGH", GH);
  CCTKi_ScheduleTraverse("PARAMCHECK", GH);
  CCTKi_ScheduleTraverse("BASEGRID", GH);
  CCTKi_ScheduleTraverse("POSTREGRIDINITIAL", GH);

  int recovered = CCTKi_RecoverIfRequested(GH);
  if (recovered) {
    /* The spectral derivatives plan FFTs with FFTW_WISDOM_ONLY, using the wisdom that
       MHD_INIT::FFT_INIT_START writes during INITIAL. INITIAL is skipped on recovery, and
       MPI wisdom depends on the process count, so regenerate it here. */
    if (CCTKi_ScheduleRunRoutine("FFT_INIT_START", GH))
      CCTK_INFO("regenerated FFTW wisdom for this process count");
    CCTKi_ScheduleTraverse("RECOVER_VARIABLES", GH);
    CCTKi_ScheduleTraverse("POST_RECOVER_VARIABLES", GH);
  } else {
    if (rank == 0) { printf("INFO (driver): setting up initial data\n"); fflush(stdout); }
    CCTKi_ScheduleTraverse("INITIAL", GH);
    CCTKi_ScheduleTraverse("POSTRESTRICTINITIAL", GH);
    CCTKi_ScheduleTraverse("POSTINITIAL", GH);
    CCTKi_ScheduleTraverse("POSTPOSTINITIAL", GH);
    if (cctki_par_carpet_.init_fill_timelevels) {
      CCTKi_FillPastTimeLevels(GH);
      if (rank == 0) { printf("INFO (driver): copied the initial data into the past time levels\n"); fflush(stdout); }
    }
    CCTKi_ScheduleTraverse("CPINITIAL", GH);
    CCTKi_GpuDataToHost();
    CCTKi_ScheduleTraverse("ANALYSIS", GH);
    CCTKi_OutputGH(GH);
    CCTKi_GpuDataToDevice();
    if (cctki_par_ioutil_.checkpoint_ID) CCTKi_Checkpoint(GH, "initial data");
  }

  if (rank == 0) { printf("INFO (driver): starting evolution\n"); fflush(stdout); }
  double last_cp_wall = MPI_Wtime();
  while (!should_terminate(GH)) {
    GH->cctk_iteration++;
    GH->cctk_time += GH->cctk_delta_time;
    CCTKi_CycleTimeLevels(GH);
    CCTKi_ScheduleTraverse("PRESTEP", GH);
    CCTKi_ScheduleTraverse("EVOL", GH);
    CCTKi_ScheduleTraverse("POSTSTEP", GH);
    CCTKi_ScheduleTraverse("CHECKPOINT", GH);
    CCTKi_GpuDataToHost();
    CCTKi_ScheduleTraverse("ANALYSIS", GH);
    CCTKi_OutputGH(GH);
    CCTKi_GpuDataToDevice();
    int every = cctki_par_ioutil_.checkpoint_every;
    double hours = cctki_par_ioutil_.checkpoint_every_walltime_hours;
    int do_cp = every > 0 && GH->cctk_iteration % every == 0;
    if (hours > 0) {
      int wall = (MPI_Wtime() - last_cp_wall) >= hours * 3600.0, gwall = 0;
      MPI_Allreduce(&wall, &gwall, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (gwall) do_cp = 1;
    }
    if (do_cp) {
      CCTKi_Checkpoint(GH, "periodic");
      last_cp_wall = MPI_Wtime();
    }
  }

  if (rank == 0) {
    printf("INFO (driver): evolution finished at iteration %d, time %.15g (%.1f s wall clock)\n", GH->cctk_iteration,
           GH->cctk_time, MPI_Wtime() - t_start);
    fflush(stdout);
  }
  CCTKi_ScheduleTraverse("TERMINATE", GH);
  if (nan_stop) {
    if (rank == 0) fprintf(stderr, "NaNChecker stopped the run: no checkpoint is written on termination, so the last "
                                   "good checkpoint is kept (exit code 3)\n");
  } else if (cctki_par_ioutil_.checkpoint_on_terminate) CCTKi_Checkpoint(GH, "terminate");
  CCTKi_ScheduleTraverse("SHUTDOWN", GH);
  CCTKi_IOFinish(GH);
  if (rank == 0 && CCTK_Equals(cctki_par_cactus_.cctk_timer_output, "full")) CCTKi_TimersReport();
  if (rank == 0) printf("Done.\n");
  CCTKi_Shutdown(nan_stop ? 3 : 0);
}
