#!/bin/bash
# SpecCosmo installer for Linux desktops and workstations. Run it from the unpacked bundle:
#
#   ./install_linux.sh            check the archive, install packages (asks for sudo), build, test,
#                                 add the speccosmo / speccosmo-gui commands and a menu entry
#   ./install_linux.sh --no-deps  skip the package step (no sudo; compilers, MPI, FFTW, HDF5 and
#                                 python3-tk already installed or loaded as modules)
#
# The build is done by setup.sh (the same script the Windows installer runs inside WSL).
# Output: ~/speccosmo (source + build), ~/.local/bin/speccosmo{,-gui}, ~/speccosmo-runs.
# A log of the run is written to ~/speccosmo-install-log.txt.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
log="$HOME/speccosmo-install-log.txt"
deps=1
[ "${1:-}" = "--no-deps" ] && deps=0

die() { echo "ERROR: $*" >&2; echo "The log is in $log" >&2; exit 1; }

exec > >(tee "$log") 2>&1
echo "SpecCosmo Linux installer, $(date)"
[ "$(uname -s)" = "Linux" ] || die "this installer is for Linux (macOS: the .dmg; Windows: the Windows bundle)"
[ "$(id -u)" != "0" ] || die "run it as your normal user, not as root (it asks for sudo when it needs it)"

cd "$here" || die "cannot enter $here"
arc="$(ls speccosmo-*-src.tar.gz 2>/dev/null | head -1)"
[ -n "$arc" ] || die "no speccosmo-*-src.tar.gz beside this script: keep the bundle's files together"
echo "checking the archive against SHA256SUMS.txt"
if command -v sha256sum >/dev/null 2>&1; then
  sha256sum -c SHA256SUMS.txt || die "checksum mismatch: download the bundle again"
else
  echo "(no sha256sum: skipped)"
fi

if [ "$deps" = 1 ]; then
  echo "== packages"
  sudo bash "$here/setup.sh" deps || die "the package step failed; to install them yourself, rerun with --no-deps"
fi
echo "== build"
bash "$here/setup.sh" build "$here/$arc" || die "the build failed"
echo "== test"
bash "$here/setup.sh" check || die "the test run failed"

# menu entry (freedesktop; harmless where there is no desktop)
apps="$HOME/.local/share/applications"
mkdir -p "$apps"
cat > "$apps/speccosmo.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=SpecCosmo
Comment=Spectral GRMHD cosmology simulations
Exec=$HOME/.local/bin/speccosmo-gui
Terminal=false
Categories=Science;Physics;Education;
EOF
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$apps" >/dev/null 2>&1

echo
echo "SpecCosmo is installed."
echo "  GUI:          SpecCosmo in the applications menu, or speccosmo-gui"
echo "  command line: mpirun -np 4 speccosmo run.par   (open a new terminal first so PATH includes ~/.local/bin)"
echo "  runs:         ~/speccosmo-runs"
