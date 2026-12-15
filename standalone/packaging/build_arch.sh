#!/usr/bin/env bash
# Build speccosmo for one macOS architecture against a conda-forge toolchain env.
#   packaging/build_arch.sh arm64|x86_64 <conda-env-prefix> [build-dir]
# The env must contain: compilers (clang/gfortran for the arch), openmpi, fftw (mpi), hdf5, cmake.
set -euo pipefail
arch="$1"; env="$2"
here="$(cd "$(dirname "$0")/.." && pwd)"
bdir="${3:-$here/build-macos-$arch}"
case "$arch" in
  arm64)  triple=arm64-apple-darwin20.0.0; target=11.0; run=(env) ;;  # (env): never an empty array
  x86_64) triple=x86_64-apple-darwin13.4.0; target=10.15; run=(arch -x86_64) ;;
  *) echo "arch must be arm64 or x86_64" >&2; exit 2 ;;
esac
export PATH="$env/bin:/usr/bin:/bin:/usr/sbin:/sbin"
export CONDA_BUILD_SYSROOT="$(xcrun --show-sdk-path)"
export SDKROOT="$CONDA_BUILD_SYSROOT"
export OMPI_CC="$env/bin/$triple-clang" OMPI_CXX="$env/bin/$triple-clang++" OMPI_FC="$env/bin/$triple-gfortran"
export MACOSX_DEPLOYMENT_TARGET=$target
"${run[@]}" "$env/bin/cmake" -S "$here" -B "$bdir" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="$OMPI_CC" -DCMAKE_CXX_COMPILER="$OMPI_CXX" -DCMAKE_Fortran_COMPILER="$OMPI_FC" \
  -DMPI_C_COMPILER="$env/bin/mpicc" -DMPI_CXX_COMPILER="$env/bin/mpicxx" -DMPI_Fortran_COMPILER="$env/bin/mpifort" \
  -DCMAKE_PREFIX_PATH="$env" -DHDF5_ROOT="$env" -DCMAKE_FIND_FRAMEWORK=NEVER \
  -DCMAKE_OSX_ARCHITECTURES=$arch -DCMAKE_OSX_DEPLOYMENT_TARGET=$target -DCMAKE_OSX_SYSROOT="$SDKROOT" \
  -DPython3_EXECUTABLE="$env/bin/python3" \
  -DCMAKE_BUILD_RPATH="$env/lib" -DCMAKE_INSTALL_RPATH="@executable_path/../lib"
"${run[@]}" "$env/bin/cmake" --build "$bdir" -j "$(sysctl -n hw.ncpu)"
file "$bdir/speccosmo"
