#!/usr/bin/env bash
# Build SpecCosmo (standalone, no Cactus required).
#
#   ./build.sh                 # Release build in ./build
#   ./build.sh --debug         # Debug build with Fortran bounds checking in ./build-debug
#   ./build.sh --prefix DIR    # also install to DIR (bin/, share/speccosmo/)
#
# Requirements: C/C++/Fortran compilers, MPI, FFTW3 with MPI support, HDF5 (C), CMake >= 3.18, Python 3.
#   macOS (Homebrew):  brew install cmake gcc open-mpi fftw hdf5
#   Linux clusters:    module load cmake gcc openmpi fftw hdf5   (names vary by site)
#
# Environment overrides: CC, CXX, FC, MPI_HOME, FFTW_DIR, HDF5_ROOT, JOBS.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
type=Release
dir="$here/build"
prefix=""
extra=()
while [ $# -gt 0 ]; do
  case "$1" in
    --debug) type=Debug; dir="$here/build-debug"
             extra+=("-DCMAKE_Fortran_FLAGS=-fcheck=all -g -fbacktrace" "-DCMAKE_C_FLAGS=-g") ;;
    --prefix) prefix="$2"; shift ;;
    --builddir) dir="$2"; shift ;;
    -h|--help) sed -n 2,14p "$0"; exit 0 ;;
    *) extra+=("$1") ;;
  esac
  shift
done

jobs="${JOBS:-$( (nproc || sysctl -n hw.ncpu) 2>/dev/null || echo 4)}"

if [ "$(uname)" = "Darwin" ]; then
  # Use one consistent toolchain: Apple clang for C/C++, Homebrew gfortran, Homebrew Open MPI.
  brew_prefix="$(brew --prefix 2>/dev/null || echo /opt/homebrew)"
  : "${CC:=clang}"
  : "${CXX:=clang++}"
  if [ -z "${FC:-}" ]; then
    for f in "$brew_prefix"/bin/gfortran-1[0-9] "$brew_prefix"/bin/gfortran; do
      [ -x "$f" ] && FC="$f"
    done
  fi
  # Open MPI's compiler wrappers must use the same compilers
  export OMPI_CC="$CC" OMPI_CXX="$CXX" OMPI_FC="$FC"
  mpi_bin="${MPI_HOME:+$MPI_HOME/bin}"
  mpi_bin="${mpi_bin:-$brew_prefix/bin}"
  extra+=("-DCMAKE_PREFIX_PATH=$brew_prefix"
          "-DMPI_C_COMPILER=$mpi_bin/mpicc" "-DMPI_CXX_COMPILER=$mpi_bin/mpicxx" "-DMPI_Fortran_COMPILER=$mpi_bin/mpifort")
  [ -z "${HDF5_ROOT:-}" ] && extra+=("-DHDF5_ROOT=$brew_prefix")
else
  # Linux: prefer the MPI compiler wrappers' underlying compilers
  : "${CC:=$(command -v gcc || command -v cc)}"
  : "${CXX:=$(command -v g++ || command -v c++)}"
  : "${FC:=$(command -v gfortran || command -v ifx || command -v ifort)}"
  if [ -n "${MPI_HOME:-}" ]; then
    extra+=("-DMPI_HOME=$MPI_HOME")
  fi
fi
[ -n "${HDF5_ROOT:-}" ] && extra+=("-DHDF5_ROOT=$HDF5_ROOT")
[ -n "$prefix" ] && extra+=("-DCMAKE_INSTALL_PREFIX=$prefix")

echo "SpecCosmo build: type=$type dir=$dir CC=$CC CXX=$CXX FC=$FC"
cmake -S "$here" -B "$dir" -DCMAKE_BUILD_TYPE="$type" \
  -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_Fortran_COMPILER="$FC" ${extra[@]+"${extra[@]}"}
cmake --build "$dir" -j "$jobs"
if [ -n "$prefix" ]; then
  cmake --install "$dir"
  echo "Installed to $prefix (run: $prefix/bin/speccosmo, GUI: python3 $prefix/share/speccosmo/gui/speccosmo_gui.py)"
fi
echo
echo "Built $dir/speccosmo"
echo "  GUI:        python3 $here/gui/speccosmo_gui.py"
echo "  Command:    $dir/speccosmo run.par        (parallel: mpirun -np N $dir/speccosmo run.par)"
