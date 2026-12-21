#!/bin/bash
# Make the Linux installer bundle from a git revision of this repository:
#
#   SpecCosmo-<version>-Linux/
#     install_linux.sh               run this
#     setup.sh                       the build steps (packaging/windows/wsl_setup.sh, shared with Windows)
#     speccosmo-<version>-src.tar.gz the source (git archive of REV)
#     SHA256SUMS.txt                 checked by the installer before anything is unpacked
#     INSTALL_LINUX.md
#   SpecCosmo-<version>-Linux.tar.gz
#
# usage: make_linux_bundle.sh [REV] [OUTDIR]      (defaults: HEAD, ./dist)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(git -C "$here" rev-parse --show-toplevel)"
rev="${1:-HEAD}"
out="${2:-$PWD/dist}"
ver="$(git -C "$repo" show "$rev:standalone/CMakeLists.txt" | sed -n 's/^project(SpecCosmo VERSION \([0-9.]*\).*/\1/p')"
[ -n "$ver" ] || ver="$(git -C "$repo" rev-parse --short "$rev")"
name="SpecCosmo-$ver-Linux"
dir="$out/$name"
rm -rf "${dir:?}" "$out/$name.tar.gz"
mkdir -p "$dir"

git -C "$repo" archive --format=tar.gz -o "$dir/speccosmo-$ver-src.tar.gz" "$rev"
git -C "$repo" show "$rev:standalone/packaging/linux/install_linux.sh" > "$dir/install_linux.sh"
git -C "$repo" show "$rev:standalone/packaging/linux/INSTALL_LINUX.md" > "$dir/INSTALL_LINUX.md"
git -C "$repo" show "$rev:standalone/packaging/windows/wsl_setup.sh" > "$dir/setup.sh"
chmod +x "$dir/install_linux.sh" "$dir/setup.sh"
( cd "$dir" && shasum -a 256 "speccosmo-$ver-src.tar.gz" setup.sh install_linux.sh > SHA256SUMS.txt )
( cd "$out" && tar czf "$name.tar.gz" "$name" )
echo "bundle: $out/$name.tar.gz"
cat "$dir/SHA256SUMS.txt"
