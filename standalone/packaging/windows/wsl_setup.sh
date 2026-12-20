#!/bin/bash
# SpecCosmo -- the Linux half of the Windows installer. install_windows.ps1 runs it inside WSL2
# (Ubuntu 24.04) as a FILE, never as a 'bash -lc' argument: wsl.exe re-parses command-line
# arguments and eats inner double quotes (found the hard way by the Aufbau installer).
#
#   wsl_setup.sh deps               as root: the Ubuntu packages the build and the GUI need
#   wsl_setup.sh build ARCHIVE      as the user: unpack the source archive, build, add launchers
#   wsl_setup.sh check              as the user: a 2-iteration test run of the installed build
#   wsl_setup.sh diag               as the user: machine state for a support request
#
# The same script runs on any Ubuntu/Debian or Fedora machine: the Linux installer (packaging/linux)
# uses it as is, and that is how it is tested without Windows.
set -u

PREFIX="$HOME/speccosmo"            # source in $PREFIX/src, build in $PREFIX/build
BIN="$HOME/.local/bin"

die() { echo "ERROR: $*" >&2; exit 1; }
# Fedora/RHEL install Open MPI under /usr/lib64/openmpi/bin, outside PATH; Debian/Ubuntu need nothing
mpi_dir() { command -v mpicc >/dev/null 2>&1 || { [ -x /usr/lib64/openmpi/bin/mpicc ] && echo /usr/lib64/openmpi/bin; }; }

deps() {
  [ "$(id -u)" = "0" ] || die "deps must run as root (the installer does this; by hand: sudo $0 deps)"
  echo "distro: $( (. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME") || echo unknown )"
  if command -v apt-get >/dev/null 2>&1; then
    export DEBIAN_FRONTEND=noninteractive
    # the same set as tests/remote-slurm/Dockerfile (the tested Ubuntu build), plus Tk and matplotlib for the GUI
    pkgs="build-essential gfortran cmake openmpi-bin libopenmpi-dev libfftw3-dev libfftw3-mpi-dev libhdf5-dev python3 python3-tk python3-matplotlib ca-certificates"
    missing=""
    for p in $pkgs; do dpkg -s "$p" >/dev/null 2>&1 || missing="$missing $p"; done
    if [ -z "$missing" ]; then echo "all packages present"; return 0; fi
    echo "installing:$missing"
    echo "(a few hundred MB from the distribution mirrors; if it looks stalled it is downloading)"
    apt-get update -q || die "apt-get update failed (network? proxy?)"
    # shellcheck disable=SC2086
    apt-get install -y -q --no-install-recommends $missing || die "apt-get install failed; the output is above"
  elif command -v dnf >/dev/null 2>&1; then
    # Fedora; RHEL/Rocky/Alma need EPEL (and CRB) for the FFTW-MPI and HDF5 packages
    pkgs="gcc gcc-c++ gcc-gfortran make cmake openmpi openmpi-devel fftw-devel fftw-openmpi-devel hdf5-devel python3 python3-tkinter python3-matplotlib"
    missing=""
    for p in $pkgs; do rpm -q "$p" >/dev/null 2>&1 || missing="$missing $p"; done
    if [ -z "$missing" ]; then echo "all packages present"; return 0; fi
    echo "installing:$missing"
    # shellcheck disable=SC2086
    dnf install -y $missing || die "dnf install failed (on RHEL/Rocky/Alma enable EPEL and CRB first); the output is above"
  else
    die "no apt-get or dnf: install a C/C++/Fortran compiler, CMake, Open MPI, FFTW3 (with MPI), HDF5 and python3-tk yourself (or load them as modules), then run the build step"
  fi
}

build() {
  arc="${1:-}"
  [ -n "$arc" ] && [ -f "$arc" ] || die "source archive not found: $arc"
  [ "$(id -u)" != "0" ] || die "build runs as the normal user, not root"
  mpibin="$(mpi_dir)"; [ -n "$mpibin" ] && export PATH="$mpibin:$PATH"
  for c in mpicc mpifort cmake gfortran python3; do
    command -v "$c" >/dev/null 2>&1 || die "$c is missing: run the deps step first (sudo $0 deps)"
  done
  mkdir -p "$PREFIX"
  # Replace the source tree, never extract over it: files the previous release had and this one
  # dropped would survive and be compiled in. The build directory goes too (CMake caches paths).
  if [ -d "$PREFIX/src" ]; then echo "removing the previous source tree"; rm -rf "${PREFIX:?}/src"; fi
  if [ -d "$PREFIX/build" ]; then echo "removing the previous build"; rm -rf "${PREFIX:?}/build"; fi
  mkdir -p "$PREFIX/src"
  echo "unpacking into $PREFIX/src"
  tar xzf "$arc" -C "$PREFIX/src" || die "could not unpack $arc"
  [ -x "$PREFIX/src/standalone/build.sh" ] || die "the archive has no standalone/build.sh -- is it a SpecCosmo source archive?"
  echo "building (5-15 minutes; the FFT and tensor-derivative files are the slow ones)"
  # one compile job per ~1.5 GB: the Fortran and FFT files are large, and WSL2 gets half the
  # PC's memory by default, so nproc jobs can run a small machine out of memory
  ncpu="$(nproc 2>/dev/null || echo 2)"
  memkb="$(awk '/^MemTotal:/ {print $2}' /proc/meminfo 2>/dev/null || echo 4000000)"
  jobs=$(( memkb / 1500000 )); [ "$jobs" -lt 1 ] && jobs=1; [ "$jobs" -gt "$ncpu" ] && jobs=$ncpu
  echo "compiling with $jobs parallel jobs ($ncpu CPUs, $(( memkb / 1024 )) MB memory)"
  JOBS="$jobs" "$PREFIX/src/standalone/build.sh" --builddir "$PREFIX/build" \
    || die "the build failed; the compiler output is above"
  [ -x "$PREFIX/build/speccosmo" ] || die "the build finished without $PREFIX/build/speccosmo"

  mkdir -p "$BIN"
  # launchers: single-quoted heredocs, so $HOME and $@ expand when they run, not now
  cat > "$BIN/speccosmo" <<'EOF'
#!/bin/sh
exec "$HOME/speccosmo/build/speccosmo" "$@"
EOF
  # the GUI finds the build through SPECCOSMO_EXE and mpirun through PATH (a desktop or Start-menu
  # launch does not read ~/.bashrc)
  cat > "$BIN/speccosmo-gui" <<'EOF'
#!/bin/sh
cd "$HOME" || exit 1
export SPECCOSMO_EXE="$HOME/speccosmo/build/speccosmo"
[ -d /usr/lib64/openmpi/bin ] && PATH="/usr/lib64/openmpi/bin:$PATH"
export PATH="$HOME/.local/bin:$PATH"
exec python3 "$HOME/speccosmo/src/standalone/gui/speccosmo_gui.py" "$@"
EOF
  chmod +x "$BIN/speccosmo" "$BIN/speccosmo-gui"
  line='export PATH="$HOME/.local/bin:$PATH"'
  grep -qxF "$line" "$HOME/.bashrc" 2>/dev/null || printf '%s\n' "$line" >> "$HOME/.bashrc"
  if [ -n "$mpibin" ]; then  # Fedora/RHEL: mpirun for the command line
    line="export PATH=\"$mpibin:\$PATH\""
    grep -qxF "$line" "$HOME/.bashrc" 2>/dev/null || printf '%s\n' "$line" >> "$HOME/.bashrc"
  fi
  mkdir -p "$HOME/speccosmo-runs"
  echo "installed: $BIN/speccosmo, $BIN/speccosmo-gui; runs go in ~/speccosmo-runs"
}

check() {
  # a tiny run through the real build: 2 processes, 2 iterations of the 32^3 example if present
  exe="$PREFIX/build/speccosmo"
  [ -x "$exe" ] || die "no build at $exe"
  par="$PREFIX/src/standalone/examples/par/Biermann_VIZ_32_GRc.par"
  [ -f "$par" ] || { echo "no example parameter file; skipping the test run"; return 0; }
  t="$(mktemp -d)"
  sed -e 's/^ *[Cc]actus::terminate .*/Cactus::terminate = "iteration"/' \
      -e 's/^ *IO::out_dir .*/IO::out_dir = "out"/' \
      -e 's/^ *IOHDF5::checkpoint .*/IOHDF5::checkpoint = "no"/' \
      -e 's/^ *IOUtil::checkpoint_on_terminate .*/IOUtil::checkpoint_on_terminate = "no"/' \
      -e 's/^ *IOHDF5::out_every .*/IOHDF5::out_every = 0/' "$par" > "$t/check.par"
  echo 'Cactus::cctk_itlast = 2' >> "$t/check.par"
  echo "test run: $(basename "$par"), 2 iterations, 2 processes"
  mpibin="$(mpi_dir)"; [ -n "$mpibin" ] && export PATH="$mpibin:$PATH"
  ( cd "$t" && mpirun --oversubscribe -np 2 "$exe" check.par > check.log 2>&1 )
  rc=$?
  tail -3 "$t/check.log"
  rm -rf "$t"
  [ "$rc" = "0" ] || die "the test run failed (exit $rc)"
  echo "test run: OK"
}

diag() {
  echo "== uname";   uname -a
  echo "== distro";  (. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME") || echo unknown
  echo "== tools";   for c in gcc gfortran cmake mpirun python3; do printf '  %-9s %s\n' "$c" "$(command -v $c || echo MISSING)"; done
  echo "== mpi";     mpirun --version 2>&1 | head -1
  echo "== tk";      python3 -c "import tkinter; print('Tk', tkinter.TkVersion)" 2>&1
  echo "== mpl";     python3 -c "import matplotlib; print('matplotlib', matplotlib.__version__)" 2>&1
  echo "== display"; echo "  DISPLAY=${DISPLAY:-<unset>} WAYLAND_DISPLAY=${WAYLAND_DISPLAY:-<unset>}"
  echo "== install"; ls -la "$PREFIX" "$PREFIX/build/speccosmo" 2>&1 | head -12
  echo "== disk";    df -h "$HOME" 2>&1 | tail -1
  echo "== cpus";    nproc
}

case "${1:-}" in
  deps)  deps ;;
  build) build "${2:-}" ;;
  check) check ;;
  diag)  diag ;;
  *) echo "usage: $0 deps | build ARCHIVE | check | diag" >&2; exit 2 ;;
esac
