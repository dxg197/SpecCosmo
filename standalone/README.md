# SpecCosmo — standalone application

SpecCosmo simulates general-relativistic magnetohydrodynamics (GRMHD) of the early universe with
spectral (FFT) or finite-difference derivatives, a BSSN space-time, dark matter, and adaptive
Runge–Kutta time integration.

This folder turns the SpecCosmo Cactus arrangement (thorns `SpecGRMHD`, `MHD_INIT`,
`MHD_Analysis` and the modified `MoL`, at the top level of this repository) into a
**self-contained program that does not need the Cactus framework or the Einstein Toolkit**.
It provides:

* `speccosmo`, an MPI program for macOS and Linux clusters;
* a **graphical interface** (`gui/speccosmo_gui.py`) for setting every parameter, running locally and
  writing SLURM/PBS job scripts;
* output in **HDF5** (CarpetIOHDF5 layout, plus XDMF files for ParaView/VisIt) and in the existing
  ASCII formats (CarpetIOScalar/CarpetIOASCII compatible), and HDF5 checkpoint/restart.

The physics is compiled directly from the thorns in the parent directory, **unmodified**, so
the Cactus build and the standalone build always use the same source. A small Cactus-compatible
runtime (`runtime/`) provides the parts of the Cactus flesh, Carpet driver, MoL interface, IO and
utility thorns that the physics uses. Interface code is generated at build time from the thorns'
`interface.ccl`, `param.ccl` and `schedule.ccl` files by `tools/cclgen.py`, so edits to the physics
or its `.ccl` files are picked up automatically.

## Building

Requirements: C, C++ and Fortran compilers; MPI; FFTW 3 with MPI support; HDF5 (C library);
CMake ≥ 3.18; Python 3.

**macOS (Homebrew)**

```bash
brew install cmake gcc open-mpi fftw hdf5
cd standalone
./build.sh
```

**Linux cluster**

```bash
module load cmake gcc openmpi fftw hdf5      # module names differ between sites
cd standalone
./build.sh                                   # or: ./build.sh --prefix $HOME/speccosmo
```

If CMake can't find a library, point it there, e.g. `FFTW_DIR=/path/to/fftw HDF5_ROOT=/path/to/hdf5 ./build.sh`.
`./build.sh --debug` builds `build-debug/` with Fortran bounds checking. To build thorns from
another location, pass `-DSPECCOSMO_THORN_DIR=/path/to/thorns` (to `build.sh` or `cmake`).

The executable is `build/speccosmo`. The build also writes `build/generated/params_schema.json`
(read by the GUI) and `build/speccosmo_config.json`, which records the MPI launcher that matches
the MPI library used for the build.

> **Use the matching `mpirun`.** If several MPI installations are present (e.g. Homebrew and MacPorts),
> the first `mpirun` on your `PATH` may belong to a different one. `speccosmo` detects this and stops
> with a message naming the correct launcher (the GUI uses it automatically).

## macOS app (no installation needed)

`SpecCosmo.app` is a universal app (Apple Silicon and Intel, macOS 11 or later) that carries its own
Open MPI, FFTW, HDF5, Fortran runtime and Python/Tk. Users need nothing else installed: open the
DMG, drag SpecCosmo to Applications, and start it.

The app also runs the simulator from a Terminal:

```bash
/Applications/SpecCosmo.app/Contents/MacOS/SpecCosmo --cli --version
/Applications/SpecCosmo.app/Contents/MacOS/SpecCosmo --mpirun -np 4 \
    /Applications/SpecCosmo.app/Contents/Resources/arm64/bin/speccosmo run.par
```

**Building the app** (maintainers). The runtime libraries come from conda-forge, whose libraries are
relocatable and support macOS 11 (Homebrew's are tied to the build machine's macOS):

```bash
# one-time: one toolchain per architecture (~1 GB each)
for a in arm64 x86_64; do
  sub=$([ $a = arm64 ] && echo osx-arm64 || echo osx-64)
  CONDA_SUBDIR=$sub conda create -y -p ~/speccosmo-$a-env -c conda-forge --override-channels \
    gfortran_$sub clang_$sub clangxx_$sub "openmpi=5" "fftw=*=mpi_openmpi*" "hdf5=*=nompi*" \
    cmake make python=3.12 tk matplotlib-base
done
packaging/build_arch.sh arm64  ~/speccosmo-arm64-env  ~/sc-build-arm64
packaging/build_arch.sh x86_64 ~/speccosmo-x86_64-env ~/sc-build-x86_64     # runs under Rosetta
python3 packaging/make_macos_app.py --arm64-env ~/speccosmo-arm64-env --arm64-build ~/sc-build-arm64 \
    --x86_64-env ~/speccosmo-x86_64-env --x86_64-build ~/sc-build-x86_64 --out dist --version 1.2.0
packaging/sign_macos.sh all dist     # Developer ID signing, DMG, notarization, stapling
```

`make_macos_app.py` checks that no library points back to the build machine and runs the
simulator, `mpirun -np 2` and Python/Tk from each architecture's tree inside the bundle.

## Graphical interface

```bash
python3 gui/speccosmo_gui.py                 # starts with the Biermann 128³ setup
python3 gui/speccosmo_gui.py my_run.par      # open an existing parameter file
```

* The tabs (**Grid & Time**, **Initial Data**, **Evolution**, **Time Integration**, **Analysis**,
  **Output**) hold every parameter, with allowed values and descriptions. Hover over a name for
  details; names that differ from the code default are shown in blue, invalid values in red.
* **Search parameters** filters all tabs.
* **Help** (or F1, or the **Help** menu) opens a guide for people new to the code: getting
  started, a searchable reference of every parameter (double-click a parameter name in the form
  to open its entry; **Show in form** goes back), the Cactus concepts that are still visible
  (thorns, parameter files, grid functions and ghost points, the schedule, output and checkpoint
  thorns), where remote runs keep their files, and the performance switches.
* **Run** saves the parameter file, starts the simulation (locally with the chosen number of MPI
  processes) and shows its output live. **Stop** ends the run cleanly after the current step,
  writing a checkpoint if checkpointing is on; **Kill** stops it immediately.
* **Export cluster job script** writes a SLURM or PBS script. It can make the job resume
  automatically from the latest checkpoint and stop with a checkpoint 10 minutes before the
  wall-time limit, so long runs can be chained by resubmitting.
* **Results** lists the scalar and 1D output files and plots them (requires `matplotlib`).

The default values come from `examples/par/Biermann_VIZ_128_GRc.par`. Only `tkinter` (part of most
Python installations) is needed.

## Command line

```bash
build/speccosmo run.par                              # one process
/opt/homebrew/bin/mpirun -np 8 build/speccosmo run.par    # MPI (use your MPI's launcher)
build/speccosmo --check run.par                      # validate parameters, print the schedule
build/speccosmo --write-params all.par run.par       # write every effective parameter value
```

Parameter files use the Cactus format, so existing files work unchanged. `ActiveThorns` is
accepted and ignored. Parameters of Cactus infrastructure thorns that have no meaning here (for
example `CarpetLib::poison_new_memory`) are accepted. Unknown parameters print a warning; use
`--strict` to treat them as errors.

To stop a running simulation cleanly, create a file named `STOP` in its output directory or send
it `SIGTERM`.

### Parallel runs

The grid is split into slabs along z that match FFTW's MPI data distribution. Any grid shape works
on any number of processes up to the number of interior points in z
(`global_nz − 2·ghost_size`); for good load balance, use a process count that divides it.

### Spectral derivatives on the CPU

By default the spectral derivatives use a distributed FFTW-MPI real-to-complex engine in the
runtime (`runtime/src/specderiv.c`) that replaces SpecGRMHD's `SpecDeriv_*` routines: each
process transforms its own z slab, one forward transform per input field. It agrees with the
original routines to round-off (see Validation) and is 1.6–1.8× faster for the whole time step
on an M1 (64³, right-hand sides of 2 steps: 62.8 s instead of 101.9 s on one process, 43.4 s
instead of 79.6 s on four). `SPECCOSMO_DERIV=original` selects the original routines.

### NVIDIA GPUs

On Linux, a build finds a CUDA compiler by itself (`-DSPECCOSMO_CUDA=on|off|auto`, default
`auto`) and then uses an NVIDIA GPU when one is present:

* **One MPI process: the whole time step runs on the GPU.** The grid-point loops of SpecGRMHD
  (`Evolution-BSSN.c`, `Evolution-MHD.c`, `Evolution-Dark.c`, `BSSN-2-ADM.c`, `matrix.c`) are
  compiled as CUDA kernels, one thread per grid point; the spectral derivatives (cuFFT), MoL's
  Runge-Kutta updates and the periodic boundaries also run there. Grid variables are in managed
  memory, so routines not yet ported (MHD_Analysis, MoL's step-size control, the initial data)
  still work on the CPU, at the cost of moving data between CPU and GPU.
* **Several MPI processes: only the spectral derivatives use the GPU.** Process 0 collects each
  field, transforms the whole grid with cuFFT and sends the derivatives back; the physics runs
  on the CPU cores of every process.

`SPECCOSMO_GPU=0` turns the GPU off, `SPECCOSMO_GPU=1` stops with an error if none is usable,
`SPECCOSMO_GPU_PHYSICS=0` keeps the physics on the CPU with one process, and
`SPECCOSMO_DERIV_TIMING=1` prints where the derivative time went. Double precision is needed,
so data-center GPUs (A100, H100) are the useful ones. The macOS app has no GPU support.

The GPU code is compiled with `--fmad=false`, so it rounds like the CPU code. This matters: with
fused multiply-adds the Biermann test differs from the CPU by up to 13% in `bssn_Axx` after one
step, because that variable is at round-off level (note 11); without them by 7e-8, the same as
cuFFT vs FFTW. It costs no measurable time.

Time per step (A100 40 GB with 16 CPU cores, Biermann setup, routines of the time step only; the
initial data take about 10 minutes at 128³, once per run):

| Grid | CPU, 16 processes | GPU, 1 process |
|------|------------------:|---------------:|
| 64³  | ≈3 s              | ≈7 s           |
| 128³ | ≈46 s             | ≈41 s          |

The GPU kernels themselves take about 4 s per step at 128³. The rest is MoL's step-size control
(`MoL_RK_Adapt`), `MoL_RK45Add` and MHD_Analysis, which run on the CPU and make the data move
between CPU and GPU memory every step; porting them is the next step. (The earlier
derivatives-only GPU path at 128³ on 16 processes: 34 s per step, against 45 s with the original
CPU derivatives.)

## Running on a remote computer

SpecCosmo can run a simulation on a Slurm or PBS cluster, or on any Linux machine you can reach
with `ssh`, **without installing anything there first**. In the GUI, use *Run on a remote
computer* on the Run tab: *Manage…* adds a computer (an `ssh` alias from `~/.ssh/config` or
`user@host`) and *Save and test connection* shows what it found (scheduler, partitions, modules,
GPUs). *Submit* sends the current parameter file; *Remote jobs…* lists jobs with their state and
last iteration and can show the log, stop a run cleanly (with a checkpoint, if enabled), cancel
it, download the results (`tar` over `ssh`; checkpoints stay remote) and resume it from its last
checkpoint.

How it works:

* The source code is packed into an archive named by its SHA-256 digest and uploaded once to
  `<work directory>/.speccosmo/runtimes/` on the remote computer. The first job compiles it there;
  later jobs with the same version reuse that build. A lock keeps two clients from building the
  same version at once.
* The build first tries the cluster's own modules (compiler, MPI, FFTW with MPI, HDF5, CMake;
  `Modules = auto` picks them, or list them yourself), which gives the cluster's native MPI. If
  that fails it creates a private conda-forge toolchain in the same cache (needs internet access
  on the cluster, a few minutes, once). The logs are kept next to the build
  (`configure-*.log`, `compile-*.log`, `conda.log`).
* Each job gets its own directory `<work directory>/runs/<name>-<time>-<id>` with the parameter
  file, the job script and the output. On a scheduler the job ends ten minutes before its wall
  time (`Cactus::max_runtime`), so it can write a checkpoint.
* GPUs: give *GPUs* (`--gpus N`) to request them from the scheduler and build with CUDA (cluster
  CUDA module, or CUDA from conda-forge matched to the GPU driver). On a single machine without
  a scheduler that has an NVIDIA GPU this happens by itself.
* Jobs are recorded in `~/.speccosmo/jobs.json` before they are submitted, so a job whose
  submission answer was lost is still found again (by its name in the queue).
* `ssh` uses your keys, agent and `~/.ssh/config`; no password is stored. Sites with two-factor
  login: connect once in a Terminal; the connection is shared for 10 minutes.

The same is available on the command line (`speccosmo_remote.py`, or
`SpecCosmo.app/Contents/MacOS/SpecCosmo --remote` from the app):

```sh
speccosmo_remote.py add mycluster mycluster --workdir /scratch/$USER/speccosmo --partition compute
speccosmo_remote.py probe mycluster
speccosmo_remote.py submit mycluster run.par --nprocs 64 --nodes 2 --walltime 12:00:00
speccosmo_remote.py jobs
speccosmo_remote.py status <job> ; speccosmo_remote.py log <job>
speccosmo_remote.py stop <job> ; speccosmo_remote.py fetch <job> ./results ; speccosmo_remote.py resume <job>
```

Tested against a single-node Slurm installation (Ubuntu 24.04, aarch64) in a container: build
with Ubuntu's own packages and with the conda-forge toolchain, submission on 2 processes, status,
log, clean stop and resume from the checkpoint, cancel, fetch, and submission from the GUI. The
container recipe is in `tests/remote-slurm/`. GPU runs were tested on a rented A100 machine (no
scheduler; Ubuntu 22.04 without MPI, so the conda-forge toolchain with CUDA 13.2 was used).

## Output

All files go to `IO::out_dir` (`$parfile` is replaced by the parameter file's name).

| Parameters | Files | Format |
|---|---|---|
| `IOHDF5::out_every`, `out_vars` | `var.h5`, `var.xmf` | HDF5, one dataset per output (`SPECGRMHD::rho it=100 tl=0 rl=0`) with Carpet attributes (`origin`, `delta`, `time`, `iorigin`, …). Open `var.xmf` in ParaView or VisIt for a time series. |
| `IOScalar::outScalar_*` | `var.minimum.asc`, `.maximum`, `.average`, `.norm2`, … | CarpetIOScalar ASCII |
| `IOASCII::out1D_*`, `out2D_*`, `out3D_*` | `var.x.asc`, `.y`, `.z`, `.d`; `var.xy.asc`, …; `var.xyz.asc` | CarpetIOASCII |
| `IOASCII::out0D_*` | `var..asc` | CarpetIOASCII 0D |
| `IOBasic::outInfo_*` | screen | table of reductions per iteration |
| `IOSpectrum::*` | `spectra/name.spectrum.asc`, `spectra.h5` | shell-averaged power spectra (below) |

Reductions follow CarpetReduce conventions: all grid points are included, and the outermost layer
in each direction has weight ½. The spectral routines rely on this convention to compute the box
size from the coordinate range.

The output directory also receives a copy of the parameter file and `parameters-effective.par`
(every parameter's value). HDF5 files contain all parameters in
`/Parameters and Global Attributes/All Parameters`.

### Output by time, scale factor or age

`IOHDF5::out_when` chooses when HDF5 output (and the spectra that follow it) is written:
`"iteration"` (every `out_every` iterations, the default), `"time"`, `"scale_factor"` or `"age"`.
With the last three, `IOHDF5::out_at` lists the values (`"1e-11 1e-10 1e-9"`), or else output is
written each time the logarithm passes a multiple of `IOHDF5::out_dlog` (0.1 = every 10.5%).
Output happens at the first iteration at or past each value; the initial data are always
written. The scale factor is MHD_Analysis's `scale_output` (the physical a, 1 today; `aa_out_avg`
is the same in code units, 1 at the start) and the age is `univ_age` in seconds. Because the two
scale factors differ only by a constant, `out_dlog` steps are the same with either; `out_at`
values are physical a.

Every HDF5 dataset carries `time`, `scale_factor` and `age` attributes, every spectrum block and
`spectra.h5` dataset too, and `cosmology.asc` lists iteration, time, scale factor, age, `aa_out_avg`, the Hubble
parameter (`HH_out_avg`), the gravitational-wave strain (`strain_avg`) and the density parameter
Ω = 8πGρ/(3H²) (1 at the critical density, from `rho_out_total_avg`) at every iteration, so any output can be mapped to a or age. `IOHDF5::xdmf_time` puts the time, scale
factor or age on ParaView/VisIt's time axis.

Tested in the Biermann setup at 32³ (`frw_linear`): with `out_when = "scale_factor"` and
`out_dlog = 0.02`, output is written at iterations 0, 5, 13, 19, 23, 27 and 30, exactly where
ln a passes a multiple of 0.02. Over those 30 iterations a grows from 4.028e-16 to 4.491e-16 and
follows a ∝ t^½ (radiation era) to 0.06%.

### Reading the output with kuibit

[kuibit](https://sbozzolo.github.io/kuibit/) reads SpecCosmo's output directory like a Cactus
simulation: 3D HDF5 variables (ghost zones removed automatically, coordinates and times from the
attributes) and the CarpetIOScalar time series.

```python
from kuibit.simdir import SimDir
sim = SimDir("output_directory")
rho = sim.gridfunctions.xyz["rho_out_diff"]       # 3D variable
print(rho.available_iterations, rho.available_times)
grid = rho[100].get_level(0)                      # UniformGridData at iteration 100
print(grid.x0, grid.dx, grid.data.shape)
series = sim.timeseries.maximum["rho_out_diff"]   # time series from rho_out_diff.maximum.asc
```

Checked with kuibit 1.6.1: the 3D data equal the HDF5 interior points exactly.

### Power spectra

Whenever HDF5 output is written (`IOSpectrum::out_every = -1`, the default; a number sets its own
frequency, 0 turns it off), every HDF5 output variable also gets its Fourier power spectrum,
averaged over spherical shells in k. `IOSpectrum::out_vars` chooses other variables; by default
variables that already hold spectra (`*_PSD`, `*spec*`) are skipped. The x, y, z components of a
vector in the same group (`b_x_out, b_y_out, b_z_out`, `Polarx, Polary, Polarz`, `bb_x, ...`) give
one spectrum of the vector (`b_out`), the sum of the component powers, split into a longitudinal
part |k·V̂|²/k² (compressive flow; for a magnetic field it measures div B) and the rest;
`component_spectra` and `vector_magnitude` add the components' and |V|'s own spectra.

The conventions are those of the `carpet_magnetic_spectrum` tool. With q̂ = FFT(q)/N (mean
subtracted unless `subtract_mean = "no"`), box volume V and shell width dk = 2π/L:

| Column | Meaning |
|---|---|
| `k_lower`, `k_upper`, `k_center`, `k_mean` | shell (s−½)dk ≤ \|k\| < (s+½)dk; mode-weighted mean k |
| `mode_count` | number of signed Fourier modes in the shell |
| `shell_power` | Σ \|q̂\|² over the shell (vectors: over the components) |
| `power_per_k` | shell_power / dk (sums to the variance when multiplied by dk) |
| `P` | V · shell_power / mode_count (units q² length³) |
| `Delta2` | k_mean³ P / (2π²), power per logarithmic k |
| `longitudinal` | the part of shell_power along k (vectors) |
| `trusted` | 1 if the shell lies inside the smallest axis Nyquist limit |

k is in inverse grid-coordinate units. Each block of the text file starts with the iteration, time,
scale factor and age of the universe (from MHD_Analysis), the mean, mean square, variance and a
Parseval check (sum of all shell powers + k = 0 power − mean square, relative; ≈1e-12). The
same data are in `spectra.h5`: one group per field, one dataset `it=NNNNNNNNNN` per output with
these columns and the same values as attributes. Each process transforms its own slab
(FFTW-MPI), so spectra cost about as much as a few spectral derivatives.

Checked against an independent numpy calculation from the 3D HDF5 output (32³ Biermann test:
shell powers agree to 3e-15, mode counts exactly, the longitudinal part to 3e-16 in trusted
shells) and across 1, 2 and 4 processes (2e-13). The `carpet_magnetic_spectrum` tool reads the
same run's HDF5 files directly; given the same shell edges (its default shells are [0, dk′),
[dk′, 2dk′), … with dk′ chosen to end at the corner of the cube), its shell powers, P and Δ²
agree with these to 1e-14, for |B| and for the vector (b_x_out, b_y_out, b_z_out).

**Bit-reproducible runs.** `MHD_INIT::FFT_INIT_START` plans the FFTs with `FFTW_EXHAUSTIVE`,
which chooses algorithms by timing them, and writes the choice to `fftw.wis`. Two runs can therefore
pick different FFT algorithms and differ at round-off level. This shows only in quantities that are
themselves round-off noise, such as the GW spectra of the shock-tube tests. Evolved variables
are unaffected.

### Gravitational-wave strain spectrum

With SpecGRMHD, each spectra output also writes `spectra/gw_strain.spectrum.asc`, one block per
output time (iteration, time, scale factor, age, H, total Ω_GW, f_H = H/2π):

| Column | Meaning |
|---|---|
| `k`, `f`, `f_today` | wavenumber (1/m; the box is N·dx in metres), f = c k/2π at that time, f·a today |
| `Omega_shell`, `Omega_GW(f)` | GW energy density of the shell over ρ_c, and per ln f |
| `h_c` | characteristic strain from the energy, h_c² = 3H²Ω_GW(f)/(2π²f²) (h_c² = f S_h) |
| `Omega_nonTT_shell` | the same sum for the non-TT part of δK_ij (scalar and vector modes) |
| `h_c_metric` | characteristic strain of the metric itself, ⟨h_ij h^ij⟩ = 2∫h_c² d ln f |

The energy is eq. (36)–(39) of Garrison & Ramirez 2017 (CQG 34 145008), ρ_GW = ⟨δK_ij δK^ij⟩/8π with
δK_ij = K_ij + Hγ_ij, but only for the transverse-traceless part (projected in Fourier space):
without the projection the density modes enter that formula with negative energy. `h_c` assumes
waves inside the horizon (f ≫ f_H); for frozen super-horizon modes (the whole box in the standard
early-universe setups, where c/H is millimetres) use `h_c_metric`. Neither is propagated to today.

### Checkpoint and restart

Set `IOUtil::checkpoint_every` (iterations), `checkpoint_every_walltime_hours` and/or
`checkpoint_on_terminate`, with `IOHDF5::checkpoint = "yes"`. Checkpoints are
`checkpoint_dir/checkpoint.itN.h5` and keep the last `checkpoint_keep` files. They hold global
arrays, so a run can restart on a different number of processes. Parameters changed during the
run (for example by the phase-transition analysis) are saved and restored. To restart, set
`IO::recover = "auto"` and `IO::recover_dir` to the checkpoint directory.

## Validation

* **Shock tube 2** (`7×7×64`, RK45CK with adaptive step size, 250 iterations) against output of the
  original Cactus build (November 2023): of the 1996 output files both runs have in
  common, 1888 are identical and 41 differ only in the last digits (summation order). That
  includes every evolved and constraint variable and the adaptive time steps. The remaining 67
  files belong to 14 `MHD_Analysis` diagnostics (spectra, scale-factor and sound/Alfvén-speed
  outputs) whose source changed in 2025, after the reference run of November 2023. After the
  non-cubic FFT fix (note 6) every evolved variable is still bit-identical; the Hamiltonian
  constraint changes because it is divided by the density (≈1e-17 here), which turns the
  ≈1e-17 round-off of spectral derivatives of the constant metric into O(1) values.
* **MPI** (Biermann setup at 32³, `frw_linear` initial data (deterministic with `random = "no"`),
  10 iterations): 1, 2 and 4 processes give the same evolved variables to round-off (≤1e-10
  relative; dark-matter density 2e-16) when `MHD_Analysis::keep_flat = "no"`. Fields that are
  themselves round-off (the `*_diff` metric deviations ≈1e-12, off-diagonal stresses) and
  `Polar` (note 2) differ. With `keep_flat = "yes"` results depend on the process count
  because of note 2 below. (An earlier check with `swave3D` initial data only covered the
  first step; see note 13.)
* **GPU physics** (A100; Biermann setup at 32³ with `swave3D` initial data, 5 iterations, one
  process; this covers only the first step, see note 13): the full GPU time step agrees with
  the CPU within 7e-8 (seed magnetic field ≈1e-53; everything else smaller);
  the CPU fallback of the CUDA build agrees with a plain build within 9e-8.
* **GPU derivatives** (A100, CUDA 13.2; Biermann setup at 32³, 5 iterations): the GPU path on 1 and 4
  processes agrees with the CPU code on 1 process as closely as the CPU code on 4 processes
  does (largest relative difference 6e-8, in the seed magnetic field of ≈1e-53; momentum 5e-9;
  everything else ≤1e-11). The CPU engine (FFTW-MPI, now the default) agrees with the original
  routines within 5.3e-8 on 1, 2, 4 and 8 processes.
* **Checkpoint/restart**: a run restarted from a checkpoint on the same number of processes is
  bit-identical to an uninterrupted run (all 2348 output files). Restarting on a different
  number of processes also works; the FFTW wisdom is regenerated automatically.

## Notes on the physics code

These came up while testing. Items 2, 3, 5–7, 12, 14 and 15 were fixed in the physics code (each in its own commit,
with the validation in the commit message); the others are reported here for the code's authors.

1. **Random perturbations depend on the number of MPI processes.** `spec_init.F90`,
   `frw_linear.F90` and `frw_rot.F90` call `RANDOM_SEED(seed1)`. The first positional argument of `RANDOM_SEED` is
   `SIZE`, an *output*, so this doesn't seed the generator. The following `RANDOM_NUMBER` calls
   continue one global stream in grid-traversal order, so the initial perturbations change with
   the number of processes. This is also true under Cactus. `RANDOM_SEED(PUT=...)` with a seed
   derived from the global position would make them reproducible.
2. **Rank-local averages in `analysis3.F90` (fixed).** `TrK_avg` and `scale` (hence the scale
   factor, Hubble rate, age and the `keep_flat` rescaling) were averaged over the points of the
   local MPI process only, ghost points included, so each process used a different "average"
   and the results depended on the number of processes. The sums are now over interior points
   and summed over all processes (`CCTK_ReduceLocScalar`). 32³ Biermann with `keep_flat =
   "yes"`: 1, 2 and 4 processes give the same scale factor, Hubble rate and Ω to 1e-12 and the
   same evolved variables to round-off.
3. **Out-of-bounds read in `analysis3.F90` (fixed).** The cosmic-era tests used `epsilon(i,j,k)`
   after the loops had finished, so the value read was whatever lay past the array. On a 68³ grid
   this crashed the run. They now use the grid average of `epsilon`.
4. **`MoL/src/SetTime.c`, `MoL_ResetDeltaTime`**: for RK45/RK45CK on the fifth substep it reads
   `alpha_array[6]` from a 6-element array. This only affects `cctk_delta_time` during the last
   stage, which the physics code doesn't use, so results are unaffected.
5. **Dealiasing in the spectral derivatives (fixed).** The "2/3 rule" blocks in `SpecDeriv_*.c`,
   `Calc_A.c` and `Scalar_Clean.c` zeroed modes with index `< N/3` or `> 2N/3`, keeping only the
   band near the Nyquist frequency: the derivative of any smooth field came out as zero. They now
   zero the middle third (|k| > N/3), the usual rule. Results of spectral runs change.
6. **Spectral derivatives on non-cubic grids (fixed).** The spectral routines store fields
   x-fastest (`i + j*nx + k*nx*ny`) and distribute z, but gave FFTW the dimensions as
   `(sizex, sizey, sizez)`, i.e. x slowest. On cubic grids that is the same transform; on any other
   shape the derivatives were wrong, even on one process (40–160 % error in a unit test with a
   smooth function; on the 7×7×64 shock tubes only 1 of 58 points was transformed, the rest were
   uninitialized memory). All 324 FFTW-MPI calls now use `(sizez, sizey, sizex)`. Cubic grids give
   bit-identical results; non-cubic grids give machine-precision derivatives (≈1e-15) on 1, 2 and 4
   processes, and MPI runs no longer need equal x and z sizes.
7. **FFTW planning overwrote its input (fixed).** `FFT_INIT_START` filled its arrays and then
   created `FFTW_EXHAUSTIVE` plans, which overwrite the arrays while timing; it now plans first.
8. **Uninitialized past time levels of the lapse.** With `fix_lapse = "yes"` the lapse is not
   evolved by MoL, but it has three time levels. Only the current level is set by the initial data,
   so after the time levels rotate at iterations 1 and 2 the first right-hand-side evaluation sees
   `alpha = 0` (`calcadm` runs before `bssn_RHS` resets it), the inverse 4-metric becomes infinite
   and the "NaN in …_dot" warnings appear. Carpet rotates time levels the same way, so Cactus runs
   are affected in the same way. `Carpet::init_fill_timelevels = "yes"` copies the initial data
   into the past levels and avoids it (in the 32³ Biermann test this changes no evolved
   variable). `SPECCOSMO_NANCHECK=1` reports where NaNs first appear.
9. **`diff = "Spectral_1d"` crashes** in `SpecDeriv_SpecGalMethod_Scalar2_1d` (called from
   `calcbssn`), in this build and before any of the changes above.
10. **The shock-tube examples do not evolve, and fail the exact solution when made to.**
    `TrK_max` defaults to 0 and the MHD right-hand side zeroes the hydro derivatives wherever
    TrK ≥ TrK_max, which in flat space is everywhere: density, pressure and velocity stay exactly
    at their initial values (also in the author's stored Cactus results, which the current code
    reproduces exactly). With `specgrmhd::TrK_max = 1e30` and `Carpet::init_fill_timelevels =
    "yes"` (note 8) shock tube 1 (ρ 1 | 0.1, p 1000 | 1, Γ = 4/3) evolves, but against the exact
    relativistic Riemann solution (p* = 28.8, v* = 0.911, shock speed 0.956) the density is off by
    ~60 % and the velocity by ~0.35 on average at t = 0.8, with the pressure at its floor in much
    of the grid. The original physics code (c866531 plus the time-level fill) fails the same way
    and goes NaN at t = 1.28, so this is not a regression; pseudospectral derivatives of
    discontinuous data are the likely cause.
11. **Some perturbation variables are at round-off level.** In the 32³ Biermann test the
    traceless extrinsic curvature `bssn_A` is ≈2e-8, about the double-precision round-off of
    TrK ≈ 9e7 that it is computed from, and `tau_dark` (≈ρ−ρ) and the seed magnetic field are
    similar. These differ by 10–30 % between compilers (e.g. with and without fused
    multiply-add, which is what makes macOS/arm64 and Linux/x86 results differ), while the
    background agrees to 1e-13. Results for these quantities are only meaningful where they
    are well above that level.
12. **Derivatives of the yx, zx, zy tensor components were zero (fixed).**
    `SpecDeriv_SpecGalMethod_Tensor` multiplied the xy, xz, yz spectra for them and then ran the
    backward transforms of xy, xz, yz again, so their own (zero-initialized) output buffers were
    returned. This routine differentiates `bssn_A`, `bssn_Ainv`, `bssn_ginv` and the fluxes
    `Flux_SS`, `Flux_SSD` and the antisymmetric `Flux_BB`, so terms such as ∂ₓF^yx were missing
    from the momentum and induction equations. Each component now uses its own spectrum, and
    is dealiased like the others. In the 32³ Biermann test this changes the momentum by 2e-11
    (relative), because the off-diagonal fluxes are tiny there.

13. **`SpecGRMHD::TrK_max` stops the evolution wherever TrK ≥ TrK_max** (default 0): the
    BSSN, MHD and dark-matter right-hand sides are set to zero there, since TrK ≥ 0 means a
    collapsing universe. Initial data without expansion (`swave3D`, where TrK starts at
    round-off zero) therefore stop evolving after the first step, and MHD_Analysis's scale
    factor, age and Hubble parameter keep their initial values. Use expanding initial data
    (`frw_linear`, as in the Biermann parameter file) or raise `TrK_max`.

14. **The `homo` plasma initial data counted the radiation twice (fixed).** `homo_mhd.F90` set
    the plasma's internal energy to the total density `eps_cof·a·T⁴` minus dark matter and
    rest mass, but not minus `irad`, which is also set as the separate radiation field
    `EErad`. Every other initial-data routine (`frw`, `frw_linear`, `frw_rot`, `spec_init`)
    subtracts it. The total density was therefore twice the Friedmann density for
    t = `itime`, and the `keep_flat` guardrail matched TrK to it, so H was √2 too large
    (H·age = 0.707 instead of 0.5) and the plasma started at 3.39e15 K instead of
    `itemp` = 2.85e15 K. With the fix (32³ Biermann, 30 iterations): H·age = 0.5000 at
    every iteration, H ∝ a⁻² (0.04%), T starts at `itemp` and falls as 1/a (0.1%).
    `turb_mhd.F90` uses the same expression but does not set `EErad`; not changed.

15. **Bug sweep, December 2026 (fixed, one commit each, tested at 32³).**
    - SpecGRMHD: reconstruction set g_tz = g_tt (z momentum flux singled out); the primitive
      solver's fallback wrote past an array; the Biermann charge used one point's ε for the
      whole grid (undefined on the GPU); the shift driver's B^y, B^z used Γ^x; reconstructed
      induction fluxes used the undensitized field; F_SS_xy used T^ty; a Newton-Jacobian
      factor ½; the initial Ricci tensor repeated a term.
    - MHD_Analysis: the evolution read the background scalars from the analysis before last
      (zeros in the first step); `analysis3` averages were per process (note 2); the EW/QCD
      velocity seeds were undefined for x < 0 and the draws covered [−0.5, −0.29];
      uninitialized spectrum buffers with `calc_spec = "no"`; `strain_avg` normalisation;
      the `analysis1` volume included the ghost zones.
    - MHD_INIT: the perturbation seeding did not seed (white noise, decomposition-dependent);
      initial wavelengths used the box length including ghost zones; the sign of Λ.
    - MoL: step-size control ignored errors ≥ 100% and NaNs, read past the stage arrays, and
      ignored a dt outside [min, max].
    - Radiation: the energy decayed with the lapse and K averaged once per step (first order in
      time, slower than a⁻⁴, the cause of the drift above critical density); the 1% reset to
      irad·a⁻⁴ could never fire (`&&` for `||`) and pointed two steps back. It now runs once per
      step at PRESTEP (`SpecGRMHD_RadiationReset`) and warns when it fires.
    Result (32³ Biermann, 40 iterations): Ω = 8πGρ/(3H²) = 1 to 1e-7 at every step (was 1.005 after
    the first step and 1.0027 at step 40), the radiation follows a⁻⁴ to 1e-6, H ∝ a⁻² to 1.5e-4,
    and 1, 2 and 4 processes give the same scale factor and initial data.

## Repository layout

```
../SpecGRMHD, ../MHD_INIT, ../MHD_Analysis, ../MoL   physics thorns (shared with the Cactus build)
runtime/           Cactus-compatible runtime: flesh API, grid driver, MoL glue, IO, Fortran bindings
runtime/ccl/       parameter/interface definitions of the replaced Cactus infrastructure thorns
tools/cclgen.py    generates bindings and the GUI parameter schema from the .ccl files
gui/               graphical interface
examples/par/      parameter files (Biermann_VIZ_128_GRc.par is the GUI default)
```

### Performance

On an Apple M1 (8 GB), the right-hand sides of the Biermann setup at 64³ take about 22 s per step on 4 processes. A
128³ run needs about 16 GB of memory, so it does not fit on an 8 GB machine. A timer report by routine is printed at the end of every run. See *NVIDIA GPUs*
for timings on a GPU machine.
