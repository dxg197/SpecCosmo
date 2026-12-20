#!/bin/bash
# Make the Windows installer bundle from a git revision of this repository:
#
#   SpecCosmo-<version>-Windows/
#     Install-SpecCosmo.cmd          double-click this
#     install_windows.ps1            the installer (runs WSL2 + Ubuntu 24.04, builds inside it)
#     wsl_setup.sh                   the Linux half
#     speccosmo-<version>-src.tar.gz the source (git archive of REV)
#     SHA256SUMS.txt                 checked by the installer before anything is unpacked
#     INSTALL_WINDOWS.md
#   SpecCosmo-<version>-Windows.zip
#
# usage: make_windows_bundle.sh [REV] [OUTDIR]      (defaults: HEAD, ./dist)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(git -C "$here" rev-parse --show-toplevel)"
rev="${1:-HEAD}"
out="${2:-$PWD/dist}"
ver="$(git -C "$repo" show "$rev:standalone/CMakeLists.txt" | sed -n 's/^project(SpecCosmo VERSION \([0-9.]*\).*/\1/p')"
[ -n "$ver" ] || ver="$(git -C "$repo" rev-parse --short "$rev")"
name="SpecCosmo-$ver-Windows"
dir="$out/$name"
rm -rf "${dir:?}" "$out/$name.zip"
mkdir -p "$dir"

# the source: everything git tracks at REV (thorns at the top, standalone/ beside them)
git -C "$repo" archive --format=tar.gz -o "$dir/speccosmo-$ver-src.tar.gz" "$rev"
for f in Install-SpecCosmo.cmd install_windows.ps1 wsl_setup.sh INSTALL_WINDOWS.md; do
  git -C "$repo" show "$rev:standalone/packaging/windows/$f" > "$dir/$f"
done
# Windows reads the .cmd and .ps1 with CRLF; bash needs LF (the installer also strips CRs)
for f in Install-SpecCosmo.cmd install_windows.ps1; do
  perl -pi -e 's/\r?\n/\r\n/' "$dir/$f"
done
# cmd.exe quits silently on a batch parse error (an unescaped ')' in echo text inside a block
# killed the elevated installer window in 1.2.0), and nothing here can run cmd.exe: lint it
python3 "$here/cmd_check.py" "$dir/Install-SpecCosmo.cmd" || { echo "cmd_check failed" >&2; exit 1; }
( cd "$dir" && shasum -a 256 "speccosmo-$ver-src.tar.gz" wsl_setup.sh > SHA256SUMS.txt )
( cd "$out" && rm -f "$name.zip" && zip -qr "$name.zip" "$name" )
echo "bundle: $out/$name.zip"
cat "$dir/SHA256SUMS.txt"
