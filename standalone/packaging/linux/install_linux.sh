#!/bin/bash
# SpecCosmo installer for Linux desktops and workstations. Run it from the unpacked bundle:
#
#   ./install_linux.sh            check the archive, install packages (asks for sudo), build, test,
#                                 add the speccosmo / speccosmo-gui commands and a menu entry
#   ./install_linux.sh --no-deps  skip the package step (no sudo; compilers, MPI, FFTW, HDF5 and
#                                 python3 with Tk already installed or loaded as modules)
#
# The build is done by setup.sh (the same script the Windows installer runs inside WSL).
# Output: ~/speccosmo (source + build), ~/.local/bin/speccosmo{,-gui}, ~/speccosmo-runs.
# A log of the run is written to ~/speccosmo-install-log.txt.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
log="$HOME/speccosmo-install-log.txt"
deps=1
for a in "$@"; do
  case "$a" in
    --no-deps) deps=0 ;;
    -h|--help) sed -n '2,11p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $a (see --help)" >&2; exit 2 ;;
  esac
done

# everything also goes to the log; the sudo password prompt is written to the terminal, not to
# stdout, so it stays visible
exec > >(tee "$log") 2>&1
tee_pid=${!:-}
finish() {
  rc=$1
  # let tee write the last lines before the shell prompt comes back
  exec >&- 2>&-
  [ -n "$tee_pid" ] && wait "$tee_pid" 2>/dev/null
  exit "$rc"
}
die() { echo "ERROR: $*"; echo "The log is in $log"; finish 1; }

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
  if ! command -v sudo >/dev/null 2>&1; then
    die "sudo is not installed. As root, run:  su -c 'bash $here/setup.sh deps'  then run ./install_linux.sh --no-deps"
  fi
  sudo bash "$here/setup.sh" deps || die "the package step failed; to install the packages yourself, rerun with --no-deps"
fi
echo "== build"
bash "$here/setup.sh" build "$here/$arc" || die "the build failed"
echo "== test"
if ! bash "$here/setup.sh" check; then
  # a cluster login node may forbid mpirun; the build itself is fine there
  [ "$deps" = 1 ] && die "the test run failed"
  echo "WARNING: the check failed (the reason is above). If it was the MPI test run: on a cluster"
  echo "login node mpirun may not be allowed, so test with a batch job instead."
fi

# menu entry (freedesktop; harmless where there is no desktop). A menu launch has no terminal, so
# a small wrapper sends the GUI's output to a log. Exec takes only double quotes (the path may
# contain a space).
apps="$HOME/.local/share/applications"
menu="$HOME/.local/bin/speccosmo-gui-menu"
mkdir -p "$apps" "$HOME/.local/bin"
cat > "$menu" <<'EOF'
#!/bin/sh
exec "$HOME/.local/bin/speccosmo-gui" "$@" >> "$HOME/.speccosmo-gui.log" 2>&1
EOF
chmod +x "$menu"
cat > "$apps/speccosmo.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=SpecCosmo
Comment=Spectral GRMHD cosmology simulations
Exec="$menu"
Terminal=false
Categories=Science;Physics;Education;
EOF
command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$apps" >/dev/null 2>&1

echo
echo "SpecCosmo is installed."
echo "  GUI:          SpecCosmo in the applications menu, or speccosmo-gui"
echo "  command line: open a new terminal, then"
echo "                  cd ~/speccosmo-runs"
echo "                  cp ~/speccosmo/src/standalone/examples/par/Biermann_VIZ_32_GRc.par run.par"
echo "                  mpirun -np 4 speccosmo run.par"
[ "$deps" = 0 ] && echo "  (load the same modules as for this install before running)"
echo "  log:          $log"
finish 0
