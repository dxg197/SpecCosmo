#!/usr/bin/env python3
"""Assemble a self-contained, universal SpecCosmo.app (Apple Silicon + Intel).

    packaging/make_macos_app.py --arm64-env ~/speccosmo-arm64-env --arm64-build ~/sc-build-arm64 \
                                --x86_64-env ~/speccosmo-x86-env --x86_64-build ~/sc-build-x86_64 \
                                [--out dist] [--version X.Y.Z]

Each architecture gets its own runtime tree, Contents/Resources/<arch>/, holding speccosmo, Open MPI
(mpirun), FFTW, HDF5, the Fortran runtime and a Python with Tk for the GUI. The trees are copied from
conda-forge environments (built by packaging/build_arch.sh), whose libraries are relocatable
(@rpath). Only the runtime closure of python/tk/openmpi/fftw/hdf5 is copied; compilers, headers,
static libraries and documentation are left out.

The bundle's main executable is a small launcher script that picks the tree for the machine, sets
the Open MPI relocation variables and starts the GUI with a Python binary placed in Contents/MacOS
(so macOS shows the app's name and icon). Signing and notarization are separate:
packaging/sign_macos.sh.
"""
import argparse
import glob
import json
import os
import plistlib
import re
import shutil
import stat
import struct
import subprocess
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
STANDALONE = os.path.dirname(HERE)
# matplotlib-base: the Results tab plots (it pulls in numpy, pillow, freetype, ...)
ROOTS = ["python", "tk", "openmpi", "fftw", "hdf5", "libgfortran5", "libgfortran", "libcxx", "llvm-openmp",
         "matplotlib-base"]
SKIP_PKGS = {"pip", "setuptools", "wheel", "ca-certificates", "tzdata"}  # matplotlib needs "packaging"
KEEP_BIN = {"python3", "python3.12", "mpirun", "mpiexec", "prterun", "prte", "prted", "pterm", "prun",
            "ompi_info", "prte_info"}
SKIP_RE = re.compile(r"^(include/|share/(man|doc|info|gtk-doc|bash-completion)/|lib/pkgconfig/|lib/cmake/|"
                     r"lib/.*\.a$|lib/.*\.la$|conda-meta/|etc/conda/|"
                     r"lib/python3\.\d+/(test|idlelib|ensurepip|lib2to3|turtledemo|tkinter/test|"
                     r"unittest/test|distutils/tests|config-3\.\d+-darwin)(/|$)|"
                     r"lib/python3\.\d+/site-packages/[^/]+/(tests?|testing)/|share/openmpi/.*wrapper-data.*|"
                     r"lib/tk8\.6/demos/|lib/tcl8\.6/tzdata/)")
ARCHS = ("arm64", "x86_64")


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, text=True, capture_output=True, **kw).stdout


def is_macho(path):
    try:
        with open(path, "rb") as fh:
            magic = fh.read(4)
    except OSError:
        return False
    return magic in (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"\xfe\xed\xfa\xcf")


def runtime_files(env):
    pk = {}
    for f in glob.glob(os.path.join(env, "conda-meta", "*.json")):
        with open(f) as fh:
            d = json.load(fh)
        pk[d["name"]] = d
    need, todo = set(), list(ROOTS)
    while todo:
        n = todo.pop()
        if n in need or n not in pk or n in SKIP_PKGS:
            continue
        need.add(n)
        todo += [re.split(r"[ =<>!]", d)[0] for d in pk[n].get("depends", [])]
    files = set()
    for n in need:
        for f in pk[n]["files"]:
            if SKIP_RE.search(f):
                continue
            if f.startswith("bin/") and os.path.basename(f) not in KEEP_BIN:
                continue
            files.add(f)
    return sorted(need), sorted(files)


def copy_tree(env, files, dest):
    for rel in files:
        src = os.path.join(env, rel)
        dst = os.path.join(dest, rel)
        if not os.path.lexists(src):
            continue
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.islink(src):
            target = os.readlink(src)
            if os.path.isabs(target):  # make absolute links relative so the tree can move
                target = os.path.relpath(os.path.join(env, os.path.relpath(target, env)), os.path.dirname(src))
            if os.path.lexists(dst):
                os.remove(dst)
            os.symlink(target, dst)
        else:
            shutil.copy2(src, dst)


def rpaths(path):
    out, lines = [], run(["/usr/bin/otool", "-l", path]).splitlines()
    for i, l in enumerate(lines):
        if "cmd LC_RPATH" in l:
            out.append(lines[i + 2].split()[1])
    return out


def fix_speccosmo(binary, env):
    for rp in rpaths(binary):
        run(["/usr/bin/install_name_tool", "-delete_rpath", rp, binary])
    run(["/usr/bin/install_name_tool", "-add_rpath", "@executable_path/../lib", binary])


def relocate_tree(tree, env):
    """conda writes the env prefix into some load commands at install time; point those at @rpath."""
    fixed = 0
    for dirpath, _, names in os.walk(tree):
        for n in names:
            p = os.path.join(dirpath, n)
            if os.path.islink(p) or not is_macho(p):
                continue
            for line in run(["/usr/bin/otool", "-L", p]).splitlines()[1:]:
                dep = line.strip().split(" (")[0]
                if dep.startswith(env + "/lib/"):
                    run(["/usr/bin/install_name_tool", "-change", dep, "@rpath/" + dep[len(env) + 5:], p])
                    fixed += 1
            for rp in rpaths(p):
                if rp.startswith(env):
                    run(["/usr/bin/install_name_tool", "-delete_rpath", rp, p])
                    fixed += 1
    return fixed


def adhoc_sign(tree):
    """Editing load commands invalidates a binary's signature, and Apple Silicon kills unsigned code.
    Re-sign ad hoc so the bundle runs as built; packaging/sign_macos.sh replaces this with the
    Developer ID signature."""
    n = 0
    for dirpath, _, names in os.walk(tree):
        for nm in names:
            p = os.path.join(dirpath, nm)
            if not os.path.islink(p) and is_macho(p):
                run(["/usr/bin/codesign", "--force", "--sign", "-", p])
                n += 1
    return n


def audit_tree(tree, env):
    """No Mach-O may reference the build environment by absolute path."""
    bad = []
    for dirpath, _, names in os.walk(tree):
        for n in names:
            p = os.path.join(dirpath, n)
            if os.path.islink(p) or not is_macho(p):
                continue
            text = run(["/usr/bin/otool", "-L", p]) + "\n".join(rpaths(p))
            if env in text or "/opt/homebrew" in text or "/usr/local/" in text:
                bad.append(p)
    return bad


# ---------------------------------------------------------------------------- icon
def _png(w, h, rgba):
    raw = b"".join(b"\x00" + bytes(rgba[y * w * 4:(y + 1) * w * 4]) for y in range(h))
    def chunk(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 6, 0, 0, 0)) +
            chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def make_icon(path_icns, workdir):
    """A two-armed spiral of glowing points on a deep-blue rounded square (generated, no assets)."""
    import math, random
    n = 1024
    px = bytearray(n * n * 4)
    r_corner, margin = 180, 80
    for y in range(n):
        for x in range(n):
            # rounded-square mask
            dx = max(margin + r_corner - x, 0, x - (n - margin - r_corner))
            dy = max(margin + r_corner - y, 0, y - (n - margin - r_corner))
            if dx * dx + dy * dy > r_corner * r_corner:
                continue
            t = ((x - n / 2) ** 2 + (y - n / 2) ** 2) ** 0.5 / (n / 2)
            i = (y * n + x) * 4
            px[i:i + 4] = bytes((int(12 + 22 * (1 - t)), int(18 + 30 * (1 - t)), int(48 + 60 * (1 - t)), 255))
    rnd = random.Random(7)
    def glow(cx, cy, rad, col, a):
        for yy in range(int(cy - rad * 3), int(cy + rad * 3) + 1):
            for xx in range(int(cx - rad * 3), int(cx + rad * 3) + 1):
                if not (0 <= xx < n and 0 <= yy < n):
                    continue
                i = (yy * n + xx) * 4
                if px[i + 3] == 0:
                    continue
                d2 = ((xx - cx) ** 2 + (yy - cy) ** 2) / (rad * rad)
                k = a * math.exp(-d2)
                for c in range(3):
                    px[i + c] = min(255, int(px[i + c] + k * col[c]))
    glow(n / 2, n / 2, 70, (255, 236, 200), 1.0)
    for s in range(2200):
        arm = s % 2
        u = rnd.random() ** 0.7
        ang = arm * math.pi + 3.6 * u * math.pi + rnd.gauss(0, 0.18)
        rad = 40 + 360 * u
        cx = n / 2 + rad * math.cos(ang)
        cy = n / 2 + 0.78 * rad * math.sin(ang)
        col = (150 + int(100 * (1 - u)), 200 + int(55 * (1 - u)), 255)
        glow(cx, cy, 2.2 + 3 * rnd.random() * (1 - u), col, 0.55 + 0.45 * rnd.random())
    iconset = os.path.join(workdir, "SpecCosmo.iconset")
    os.makedirs(iconset, exist_ok=True)
    big = os.path.join(iconset, "icon_512x512@2x.png")
    with open(big, "wb") as fh:
        fh.write(_png(n, n, px))
    for size in (16, 32, 128, 256, 512):
        for scale in (1, 2):
            px_size = size * scale
            name = "icon_%dx%d%s.png" % (size, size, "@2x" if scale == 2 else "")
            if name == "icon_512x512@2x.png":
                continue
            run(["sips", "-z", str(px_size), str(px_size), big, "--out", os.path.join(iconset, name)])
    run(["iconutil", "-c", "icns", iconset, "-o", path_icns])


LAUNCHER = r'''#!/bin/bash
# SpecCosmo launcher: pick the runtime for this Mac, make Open MPI relocatable, start the GUI.
here="$(cd "$(dirname "$0")/.." && pwd)"
arch="$(uname -m)"
if [ "$arch" != arm64 ] && [ "$(/usr/sbin/sysctl -n sysctl.proc_translated 2>/dev/null)" = 1 ]; then arch=arm64; fi
[ "$arch" = arm64 ] || arch=x86_64
case "$SPECCOSMO_ARCH" in arm64|x86_64) arch="$SPECCOSMO_ARCH" ;; esac  # tests: force one half
R="$here/Resources/$arch"
export SPECCOSMO_HOME="$here/Resources/share"
export SPECCOSMO_EXE="$R/bin/speccosmo"
export SPECCOSMO_MPIEXEC="$R/bin/mpirun"
export SPECCOSMO_ALWAYS_MPIRUN=1
export OPAL_PREFIX="$R" PRTE_PREFIX="$R" PMIX_PREFIX="$R"
export PYTHONHOME="$R" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export TCL_LIBRARY="$R/lib/tcl8.6" TK_LIBRARY="$R/lib/tk8.6"
export PATH="$R/bin:/usr/bin:/bin:/usr/sbin:/sbin"
# Python runs with -s, not -I: isolated mode ignores PYTHONHOME, and Python would then look for its
# standard library at the build machine's path. Clear the variables a user's shell could add instead.
unset PYTHONPATH PYTHONSTARTUP PYTHONEXECUTABLE PYTHONSAFEPATH PYTHONINSPECT
if [ "$1" = "--selftest" ]; then
  # every module must load from inside the app (a signed app may not load outside code)
  exec "$here/MacOS/python-$arch" -s -c "
import sys, os
sys.path.insert(0, os.environ['SPECCOSMO_HOME'] + '/gui')
import subprocess, ssl, json, tkinter, matplotlib
matplotlib.use('TkAgg')
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import speccosmo_remote, speccosmo_analyze, speccosmo_gui
app = os.path.realpath('$here/..')
out = [f for f in (getattr(m, '__file__', None) for m in list(sys.modules.values())) if f and not os.path.realpath(f).startswith(app + os.sep)]
assert sys.prefix == '$R', 'sys.prefix is %s' % sys.prefix
assert not out, 'modules loaded from outside the app: %s' % out[:5]
rid = speccosmo_remote.runtime_package()[0]  # the sources remote runs upload
print('selftest OK', '$arch', sys.version.split()[0], 'matplotlib', matplotlib.__version__, len(sys.modules), 'modules', rid)
"
fi
if [ "$1" = "--cli" ]; then shift; exec "$R/bin/speccosmo" "$@"; fi
if [ "$1" = "--mpirun" ]; then shift; exec "$R/bin/mpirun" "$@"; fi
if [ "$1" = "--remote" ]; then shift; exec "$here/MacOS/python-$arch" -s "$here/Resources/share/gui/speccosmo_remote.py" "$@"; fi
exec "$here/MacOS/python-$arch" -s "$here/Resources/share/gui/speccosmo_gui.py" "$@"
'''


def build(args):
    out = os.path.abspath(args.out)
    app = os.path.join(out, "SpecCosmo.app")
    if os.path.exists(app):
        shutil.rmtree(app)
    contents = os.path.join(app, "Contents")
    macos = os.path.join(contents, "MacOS")
    res = os.path.join(contents, "Resources")
    os.makedirs(macos)
    os.makedirs(res)
    report = {"version": args.version, "archs": {}}
    schema = None
    for arch in ARCHS:
        env = os.path.realpath(os.path.expanduser(getattr(args, arch + "_env")))
        bdir = os.path.realpath(os.path.expanduser(getattr(args, arch + "_build")))
        tree = os.path.join(res, arch)
        pkgs, files = runtime_files(env)
        copy_tree(env, files, tree)
        shutil.copy2(os.path.join(bdir, "speccosmo"), os.path.join(tree, "bin", "speccosmo"))
        fix_speccosmo(os.path.join(tree, "bin", "speccosmo"), env)
        schema = schema or os.path.join(bdir, "generated", "params_schema.json")
        # Python for the GUI lives in Contents/MacOS so macOS attributes the window to the app
        py = os.path.join(macos, "python-" + arch)
        shutil.copy2(os.path.realpath(os.path.join(env, "bin", "python3.12")), py)
        for rp in rpaths(py):
            run(["/usr/bin/install_name_tool", "-delete_rpath", rp, py])
        run(["/usr/bin/install_name_tool", "-add_rpath", "@executable_path/../Resources/%s/lib" % arch, py])
        report.setdefault("relocated", {})[arch] = relocate_tree(tree, env)
        bad = audit_tree(tree, env) + audit_tree(macos, env)
        if bad:
            sys.exit("ABORT: absolute build paths remain in:\n  " + "\n  ".join(bad))
        report.setdefault("adhoc_signed", {})[arch] = adhoc_sign(tree) + adhoc_sign(macos)
        # byte-compile the stdlib now: a signed app must never write into itself
        pre = ["arch", "-" + arch] if arch == "x86_64" else []
        subprocess.run(pre + [py, "-s", "-m", "compileall", "-q", "-j", "0",
                              os.path.join(tree, "lib", "python3.12")],
                       env={"PYTHONHOME": tree, "PATH": "/usr/bin:/bin"}, check=False, capture_output=True)
        report["archs"][arch] = {"packages": pkgs, "files": len(files)}
    share = os.path.join(res, "share")
    shutil.copytree(os.path.join(STANDALONE, "gui"), os.path.join(share, "gui"),
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store"))
    shutil.copytree(os.path.join(STANDALONE, "examples"), os.path.join(share, "examples"),
                    ignore=shutil.ignore_patterns(".DS_Store"))
    os.makedirs(os.path.join(share, "share", "speccosmo"), exist_ok=True)
    shutil.copy2(schema, os.path.join(share, "share", "speccosmo", "params_schema.json"))
    shutil.copy2(os.path.join(STANDALONE, "README.md"), os.path.join(share, "README.md"))
    # the sources, for remote runs: speccosmo_remote.source_root() looks for share/thorns/<thorn> and
    # uploads them with runtime/, tools/ and CMakeLists.txt to be compiled on the remote computer
    repo = os.path.dirname(STANDALONE)
    for t in ("MHD_Analysis", "MHD_INIT", "MoL", "SpecGRMHD"):
        shutil.copytree(os.path.join(repo, t), os.path.join(share, "thorns", t),
                        ignore=shutil.ignore_patterns("par", "test", "doc", "__pycache__", "*.pyc", "*.o", "*.mod",
                                                      ".*"))
    for sub in ("runtime", "tools"):
        shutil.copytree(os.path.join(STANDALONE, sub), os.path.join(share, sub),
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".*"))
    shutil.copy2(os.path.join(STANDALONE, "CMakeLists.txt"), os.path.join(share, "CMakeLists.txt"))
    # byte-compile the GUI with the bundled Python 3.12 (the .pyc the app will actually use)
    tree = os.path.join(res, "arm64")
    subprocess.run([os.path.join(macos, "python-arm64"), "-s", "-m", "compileall", "-q", os.path.join(share, "gui")],
                   env={"PYTHONHOME": tree, "PATH": "/usr/bin:/bin"}, check=False, capture_output=True)
    launcher = os.path.join(macos, "SpecCosmo")
    with open(launcher, "w") as fh:
        fh.write(LAUNCHER)
    os.chmod(launcher, 0o755)
    make_icon(os.path.join(res, "SpecCosmo.icns"), os.path.join(out, "icon-work"))
    shutil.rmtree(os.path.join(out, "icon-work"), ignore_errors=True)
    with open(os.path.join(contents, "Info.plist"), "wb") as fh:
        plistlib.dump({
            "CFBundleName": "SpecCosmo", "CFBundleDisplayName": "SpecCosmo",
            "CFBundleIdentifier": "com.generativegenius.speccosmo",
            "CFBundleExecutable": "SpecCosmo", "CFBundleIconFile": "SpecCosmo",
            "CFBundlePackageType": "APPL", "CFBundleShortVersionString": args.version,
            "CFBundleVersion": args.version, "LSMinimumSystemVersion": "11.0",
            "LSArchitecturePriority": ["arm64", "x86_64"],
            "NSHighResolutionCapable": True, "NSRequiresAquaSystemAppearance": False,
            "CFBundleDocumentTypes": [{"CFBundleTypeName": "SpecCosmo parameter file",
                                       "CFBundleTypeExtensions": ["par"], "CFBundleTypeRole": "Editor"}],
        }, fh)
    with open(os.path.join(out, "SpecCosmo-bundle-report.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    return app


def verify(app):
    """Run the bundled tools of every architecture from the bundle itself."""
    ok = True
    for arch in ARCHS:
        R = os.path.join(app, "Contents", "Resources", arch)
        pre = ["arch", "-" + arch]
        env = {"OPAL_PREFIX": R, "PRTE_PREFIX": R, "PMIX_PREFIX": R, "PYTHONHOME": R,
               "PYTHONDONTWRITEBYTECODE": "1", "TCL_LIBRARY": R + "/lib/tcl8.6", "TK_LIBRARY": R + "/lib/tk8.6",
               "PATH": R + "/bin:/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp")}
        py = os.path.join(app, "Contents", "MacOS", "python-" + arch)
        checks = [
            ("speccosmo --version", pre + [R + "/bin/speccosmo", "--version"]),
            ("mpirun -np 2 speccosmo --version", pre + [R + "/bin/mpirun", "--oversubscribe", "-np", "2",
                                                        R + "/bin/speccosmo", "--version"]),
            ("launcher --selftest", pre + ["/usr/bin/env", "SPECCOSMO_ARCH=" + arch,
                                           os.path.join(app, "Contents", "MacOS", "SpecCosmo"), "--selftest"]),
        ]
        for name, cmd in checks:
            p = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=120)
            good = p.returncode == 0
            ok &= good
            print("%-7s %-36s %s %s" % (arch, name, "OK " if good else "FAIL",
                                       (p.stdout.strip().splitlines() or [""])[0][:60] if good else p.stderr[-400:]))
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ARCHS:
        ap.add_argument("--%s-env" % a, required=True, dest=a + "_env")
        ap.add_argument("--%s-build" % a, required=True, dest=a + "_build")
    ap.add_argument("--out", default=os.path.join(STANDALONE, "dist"))
    ap.add_argument("--version", default="1.1.0")
    a = ap.parse_args()
    app = build(a)
    print("built", app, run(["du", "-sh", app]).split()[0])
    sys.exit(0 if verify(app) else 1)
