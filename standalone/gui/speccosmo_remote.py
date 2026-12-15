#!/usr/bin/env python3
"""Run SpecCosmo on remote computers over ssh: Slurm or PBS clusters, or plain Linux machines.

Nothing has to be installed on the remote computer beforehand. On first use the source code (pinned
by a SHA-256 digest) is uploaded to a cache in the remote work directory and compiled there:

  1. with the cluster's own modules (compiler, MPI, FFTW, HDF5, CMake; CUDA when GPUs are used),
     which gives the native interconnect and GPU stack; or, if that fails,
  2. with a private conda-forge toolchain that the build downloads into the cache (needs internet
     access from the remote computer); or
  3. from a prebuilt Linux bundle uploaded from this computer, for machines without internet.

The build is reused by every later job with the same source digest. Jobs are tracked in
~/.speccosmo/jobs.json, so the GUI or this command can reconnect to them at any time.

Credentials: ssh uses your own keys, agent and ~/.ssh/config; no password is stored. For sites
that require interactive login (2FA), log in once in a Terminal with the same host name: the
shared connection (ControlMaster) is then reused for 10 minutes.

Command line:
    speccosmo_remote.py add NAME HOST [--workdir DIR] [--scheduler auto|slurm|pbs|direct] ...
    speccosmo_remote.py list | probe NAME | build NAME
    speccosmo_remote.py submit NAME run.par [--nprocs N] [--nodes N] [--walltime HH:MM:SS] ...
    speccosmo_remote.py jobs | status JOB | log JOB | stop JOB | cancel JOB | fetch JOB [DEST] | resume JOB
    speccosmo_remote.py analyze JOB [summary | list | get FILE]   (reduced on the remote computer)
"""
import argparse
import datetime
import gzip
import hashlib
import io
import json
import os
import re
import secrets
import shlex
import subprocess
import sys
import tarfile
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from speccosmo_analyze import format_summary  # noqa: E402 - re-exported for the GUI
CONFIG_DIR = os.path.expanduser(os.environ.get("SPECCOSMO_CONFIG_DIR", "~/.speccosmo"))
REMOTES_FILE = os.path.join(CONFIG_DIR, "remotes.json")
JOBS_FILE = os.path.join(CONFIG_DIR, "jobs.json")
BEGIN, END = "@@SPECCOSMO-BEGIN@@", "@@SPECCOSMO-END@@"
THORNS = ("MHD_Analysis", "MHD_INIT", "MoL", "SpecGRMHD")


class RemoteError(RuntimeError):
    pass


# ----------------------------------------------------------------------------- configuration
def _load(path, default):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return default


def _save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
    os.replace(tmp, path)


PROFILE_DEFAULTS = {
    "host": "",            # ssh destination: an alias from ~/.ssh/config, or user@host
    "port": "",
    "ssh_options": "",     # extra ssh arguments, e.g. "-i ~/.ssh/cluster_key -J gateway"
    "workdir": "~/speccosmo",
    "scheduler": "auto",   # auto | slurm | pbs | direct (run on the machine itself, no scheduler)
    "partition": "", "account": "", "qos": "",
    "modules": "auto",     # auto | none | explicit space-separated module names to load
    "setup": "",           # extra shell lines run before building and before each job
    "toolchain": "auto",   # auto (modules, then conda) | modules | conda | bundle
    "launcher": "auto",    # auto | mpirun | srun
    "gpus": "auto",        # auto | none | N per node
}


def profiles():
    return _load(REMOTES_FILE, {})


def get_profile(name):
    p = profiles().get(name)
    if not p:
        raise RemoteError("no remote computer called %r (add it with: speccosmo_remote.py add)" % name)
    q = dict(PROFILE_DEFAULTS)
    q.update(p)
    q["name"] = name
    return q


def save_profile(name, **fields):
    allp = profiles()
    p = allp.get(name, {})
    for k, v in fields.items():
        if k in PROFILE_DEFAULTS and v is not None:
            p[k] = v
    if not p.get("host"):
        raise RemoteError("a host is required")
    allp[name] = p
    _save(REMOTES_FILE, allp)
    return get_profile(name)


def delete_profile(name):
    allp = profiles()
    allp.pop(name, None)
    _save(REMOTES_FILE, allp)


def jobs():
    return _load(JOBS_FILE, [])


def get_job(job_id):
    for j in jobs():
        if j["id"] == job_id or j["id"].startswith(job_id):
            return j
    raise RemoteError("no job %r in %s" % (job_id, JOBS_FILE))


_jobs_lock = threading.Lock()  # the GUI updates jobs.json from several threads


def update_job(job):
    with _jobs_lock:
        allj = [j for j in jobs() if j["id"] != job["id"]]
        allj.append(job)
        allj.sort(key=lambda j: j.get("submitted", ""))
        _save(JOBS_FILE, allj)


def merge_job(job_id, fields):
    """Update some fields of the stored record as it is now (another thread may have changed it while
    we were talking to the remote computer). A job removed meanwhile stays removed."""
    with _jobs_lock:
        allj = jobs()
        for j in allj:
            if j["id"] == job_id:
                j.update(fields)
                _save(JOBS_FILE, allj)
                return j
    return dict({"id": job_id}, **fields)  # removed from the list meanwhile: not stored again


# ----------------------------------------------------------------------------- ssh transport
class Remote:
    def __init__(self, profile):
        self.p = profile
        # ssh control sockets: Unix socket paths are limited to 104 bytes on macOS; the path is
        # <dir>/<40-character %C hash>, and ssh first binds a temporary name 17 characters longer
        self.cm_dir = os.path.join(CONFIG_DIR, "cm")
        if len(self.cm_dir) + 1 + 40 + 17 > 103:
            self.cm_dir = "/tmp/speccosmo-cm-%d" % os.getuid()
        os.makedirs(self.cm_dir, mode=0o700, exist_ok=True)
        os.chmod(self.cm_dir, 0o700)

    def _ssh_base(self):
        cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", "-o", "ServerAliveInterval=30",
               "-o", "ControlMaster=auto", "-o", "ControlPersist=600",
               "-o", "ControlPath=" + os.path.join(self.cm_dir, "%C")]
        if self.p.get("port"):
            cmd += ["-p", str(self.p["port"])]
        if self.p.get("ssh_options"):
            cmd += [os.path.expanduser(x) for x in shlex.split(self.p["ssh_options"])]
        return cmd + [self.p["host"]]

    def run(self, script, timeout=300, check=True, stdin_data=None):
        """Run a bash script in a login shell on the remote; return the text between the markers
        (login banners and module messages outside them are ignored)."""
        setup = self.p.get("setup") or ""
        body = "%s\necho %s\n%s\nrc=$?\necho %s\nexit $rc\n" % (setup, BEGIN, script, END)
        if stdin_data is not None:
            cmd = self._ssh_base() + ["bash -lc %s" % shlex.quote(body)]
            data = stdin_data
        else:
            cmd = self._ssh_base() + ["bash -l -s"]
            data = body.encode()
        try:
            p = subprocess.run(cmd, input=data, capture_output=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            raise RemoteError("%s: no answer within %d s" % (self.p["host"], timeout))
        out = p.stdout.decode(errors="replace")
        err = p.stderr.decode(errors="replace")
        if p.returncode == 255:
            raise RemoteError("cannot connect to %s: %s" % (self.p["host"], err.strip()[-500:] or "ssh failed"))
        if BEGIN in out:
            out = out.split(BEGIN, 1)[1]
            out = out.split(END, 1)[0] if END in out else out
        out = out.strip("\n")
        if check and p.returncode != 0:
            raise RemoteError("remote command failed (exit %d):\n%s\n%s" % (p.returncode, out[-1500:], err[-800:]))
        return out

    def upload_tar(self, tar_bytes, remote_dir, timeout=1800):
        self.run("mkdir -p %s && tar -xzf - -C %s" % (_q(remote_dir), _q(remote_dir)),
                 stdin_data=tar_bytes, timeout=timeout)

    def put_file(self, data, remote_path):
        self.run("mkdir -p %s && cat > %s" % (_q(os.path.dirname(remote_path)), _q(remote_path)),
                 stdin_data=data if isinstance(data, bytes) else data.encode())

    def download_dir(self, remote_dir, local_dir, excludes=(), timeout=7200):
        os.makedirs(local_dir, exist_ok=True)
        ex = " ".join("--exclude=%s" % shlex.quote(e) for e in excludes)
        cmd = self._ssh_base() + ["bash -lc %s" % shlex.quote("cd %s && tar -czf - %s ." % (_q(remote_dir), ex))]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as p:
            try:
                tf = tarfile.open(fileobj=p.stdout, mode="r|gz")
            except tarfile.ReadError:
                p.wait()
                raise RemoteError("download failed: %s" % (p.stderr.read().decode(errors="replace")[-500:]
                                                           or "no data from %s" % self.p["host"]))
            with tf:
                for m in tf:
                    if m.name.startswith("/") or ".." in m.name.split("/") or not (m.isfile() or m.isdir()):
                        continue  # never write outside the destination; skip links and devices
                    if hasattr(tarfile, "data_filter"):
                        tf.extract(m, local_dir, filter="data")
                    else:
                        tf.extract(m, local_dir)
            err = p.stderr.read().decode(errors="replace")
            rc = p.wait()
            if rc == 1 and "changed as we read it" in err:
                return  # GNU tar: a file of the running job grew meanwhile; everything was copied
            if rc != 0:
                raise RemoteError("download failed: %s" % err[-500:])


def _q(path):
    """Quote a remote path but keep a leading ~/ expandable."""
    if path.startswith("~/"):
        return '"$HOME"/' + shlex.quote(path[2:])
    return shlex.quote(path)


# ----------------------------------------------------------------------------- probing
PROBE = r'''
kv() { printf '%s=%s\n' "$1" "$2"; }
kv arch "$(uname -m)"
kv os "$( (. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME") || uname -sr)"
kv glibc "$(ldd --version 2>&1 | head -1 | awk '{print $NF}')"
kv cores "$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN)"
kv mem_gb "$(awk '/MemTotal/ {printf "%d", $2/1048576}' /proc/meminfo 2>/dev/null)"
mkdir -p WORKDIR && kv workdir "$(cd WORKDIR && pwd)"
for c in sbatch squeue scancel sinfo sacct qsub qstat qdel srun mpirun cmake gcc gfortran python3 nvidia-smi nvcc curl wget bzip2; do
  kv "cmd_$c" "$(command -v $c 2>/dev/null)"
done
if type module >/dev/null 2>&1; then kv modules yes
  module -t avail 2>&1 | grep -iE '^(gcc|gnu|prgenv|openmpi|mpich|mvapich|impi|intel|oneapi|fftw|hdf5|cmake|cuda|nvhpc)' \
    | sed 's/(default)//; s/(D)//' | head -400 | while read -r m; do kv mod "$m"; done
fi
if command -v nvidia-smi >/dev/null 2>&1; then
  kv gpus "$(nvidia-smi -L 2>/dev/null | grep -c GPU)"
  kv gpu_name "$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)"
fi
if command -v sinfo >/dev/null 2>&1; then
  sinfo -h -o '%P|%c|%m|%l|%G|%D|%a' 2>/dev/null | head -40 | while read -r l; do kv partition "$l"; done
fi
if command -v curl >/dev/null 2>&1; then
  kv internet "$(curl -s -m 8 -o /dev/null -w '%{http_code}' https://conda.anaconda.org/conda-forge/channeldata.json)"
fi
'''


def probe(profile):
    r = Remote(profile)
    out = r.run(PROBE.replace("WORKDIR", _q(profile["workdir"])), timeout=120)
    info = {"mods": [], "partitions": []}
    for line in out.splitlines():
        if "=" not in line:
            continue
        k, v = line.split("=", 1)
        if k == "mod":
            info["mods"].append(v.strip())
        elif k == "partition":
            f = v.split("|")
            if len(f) >= 7:
                info["partitions"].append({"name": f[0].rstrip("*"), "default": f[0].endswith("*"),
                                           "cpus": f[1], "mem_mb": f[2], "timelimit": f[3], "gres": f[4],
                                           "nodes": f[5], "avail": f[6]})
        else:
            info[k] = v.strip()
    sched = profile["scheduler"]
    if sched == "auto":
        sched = "slurm" if info.get("cmd_sbatch") else "pbs" if info.get("cmd_qsub") else "direct"
    info["scheduler"] = sched
    info["has_internet"] = info.get("internet", "") == "200"
    info["gpu_partitions"] = [p["name"] for p in info["partitions"] if "gpu" in p["gres"].lower()]
    return info


def describe(info):
    lines = ["%s, %s cores, %s GB RAM, %s" % (info.get("os", "?"), info.get("cores", "?"), info.get("mem_gb", "?"),
                                              info.get("arch", "?")),
             "work directory: %s" % info.get("workdir", "?"),
             "scheduler: %s" % info["scheduler"]]
    if info["partitions"]:
        lines.append("partitions: " + ", ".join("%s%s (%s cpus, %s)" % (p["name"], "*" if p["default"] else "",
                                                                        p["cpus"], p["timelimit"])
                                               for p in info["partitions"][:8]))
    if info.get("gpus"):
        lines.append("GPUs on this node: %s x %s" % (info["gpus"], info.get("gpu_name", "")))
    if info["gpu_partitions"]:
        lines.append("GPU partitions: " + ", ".join(info["gpu_partitions"]))
    lines.append("module system: %s (%d relevant modules)" % ("yes" if info.get("modules") else "no", len(info["mods"])))
    lines.append("internet access: %s" % ("yes" if info["has_internet"] else "no"))
    return "\n".join(lines)


# ----------------------------------------------------------------------------- runtime (source) package
def source_root():
    """The repository root holding the thorns (standalone/ is inside it)."""
    standalone = os.path.dirname(HERE)
    for cand in (os.path.dirname(standalone), os.path.join(standalone, "thorns")):
        if all(os.path.isfile(os.path.join(cand, t, "interface.ccl")) for t in THORNS):
            return standalone, cand
    raise RemoteError("cannot find the thorn sources next to %s" % standalone)


def _source_files():
    standalone, thorn_dir = source_root()
    files = []
    for t in THORNS:
        for dp, dn, fn in os.walk(os.path.join(thorn_dir, t)):
            dn[:] = sorted(d for d in dn if d not in ("par", "test", "doc", "__pycache__") and not d.startswith("."))
            for f in sorted(fn):
                if not f.startswith(".") and not f.endswith((".pyc", ".o", ".mod")):
                    files.append((os.path.join(dp, f), os.path.join("src", os.path.relpath(os.path.join(dp, f), thorn_dir))))
    for sub in ("runtime", "tools"):
        for dp, dn, fn in os.walk(os.path.join(standalone, sub)):
            dn[:] = sorted(d for d in dn if d != "__pycache__" and not d.startswith("."))
            for f in sorted(fn):
                if not f.startswith(".") and not f.endswith(".pyc"):
                    files.append((os.path.join(dp, f), os.path.join("src", "standalone", os.path.relpath(os.path.join(dp, f), standalone))))
    files.append((os.path.join(standalone, "CMakeLists.txt"), "src/standalone/CMakeLists.txt"))
    return sorted(files, key=lambda t: t[1])


def runtime_package():
    """(runtime_id, tar.gz bytes): deterministic archive of the sources; the id is its tree digest."""
    h = hashlib.sha256()
    entries = []
    for src, arc in _source_files():
        with open(src, "rb") as fh:
            data = fh.read()
        h.update(arc.encode() + b"\0" + hashlib.sha256(data).digest())
        entries.append((arc, data, os.access(src, os.X_OK)))
    build_script = BUILD_SCRIPT.encode()
    h.update(b"build.sh\0" + hashlib.sha256(build_script).digest())
    entries.append(("build.sh", build_script, True))
    rid = "sc-" + h.hexdigest()[:16]
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tf:
            for arc, data, exe in entries:
                ti = tarfile.TarInfo(arc)
                ti.size, ti.mtime, ti.mode = len(data), 0, 0o755 if exe else 0o644
                tf.addfile(ti, io.BytesIO(data))
    return rid, buf.getvalue()


# The remote build. Writes env.sh (sourced by every job) and build-info.json; .complete marks success.
BUILD_SCRIPT = r'''#!/bin/bash
# SpecCosmo remote build:  build.sh <toolchain: auto|modules|conda|bundle> <modules: auto|none|"m1 m2"> <cuda: 0|1>
set -u
RT="$(cd "$(dirname "$0")" && pwd)"; cd "$RT"
TOOLCHAIN="${1:-auto}"; MODULES="${2:-auto}"; WANT_CUDA="${3:-0}"
CACHE="$(cd "$RT/.." && pwd)"
log() { echo "[speccosmo-build] $*"; }
NPROC="$(nproc 2>/dev/null || echo 4)"; [ "$NPROC" -gt 16 ] && NPROC=16

pick() {  # newest module whose name matches the regex (case-insensitive)
  module -t avail 2>&1 | sed 's/(default)//; s/(D)//; s/:$//' | grep -iE "^($1)(/|$)" | grep -v ':$' | sort -V | tail -1
}

find_fftw() {
  for d in "${FFTW_DIR:-}" "${FFTW_ROOT:-}" "${FFTW_HOME:-}" "${EBROOTFFTW:-}" "${FFTW3_DIR:-}" "${FFTW_INC:+$FFTW_INC/..}" "${CONDA_PREFIX:-}"; do
    [ -n "$d" ] && [ -f "$d/include/fftw3-mpi.h" ] && { echo "$d"; return; }
  done
  for p in $(echo "${CPATH:-}:${C_INCLUDE_PATH:-}:${CPLUS_INCLUDE_PATH:-}:/usr/include:/usr/local/include" | tr ':' ' '); do
    [ -f "$p/fftw3-mpi.h" ] && { echo "$(dirname "$p")"; return; }
  done
}

configure_and_build() {  # $1 = description, $2 = log tag; compilers are the MPI wrappers on PATH
  local tag="$2" fftw; fftw="$(find_fftw)"
  [ -n "$fftw" ] && export FFTW_DIR="$fftw"
  local cuda_flag="-DSPECCOSMO_CUDA=off"
  if [ "$WANT_CUDA" = 1 ]; then
    command -v nvcc >/dev/null 2>&1 || { log "no nvcc for a GPU build ($1)"; return 1; }
    cuda_flag="-DSPECCOSMO_CUDA=on"
    # compile for the GPU on this machine if there is one, else for the usual architectures
    local cc; cc="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d ' .')"
    [ -n "$cc" ] && cuda_flag="$cuda_flag -DCMAKE_CUDA_ARCHITECTURES=$cc"
  fi
  rm -rf build
  cmake -S src/standalone -B build -DCMAKE_BUILD_TYPE=Release -DSPECCOSMO_THORN_DIR="$RT/src" \
        -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_Fortran_COMPILER=mpifort \
        -DMPI_C_COMPILER=mpicc -DMPI_CXX_COMPILER=mpicxx -DMPI_Fortran_COMPILER=mpifort \
        ${HDF5_DIR:+-DHDF5_ROOT=$HDF5_DIR} $cuda_flag > "configure-$tag.log" 2>&1 \
    || { log "configure failed ($1), see configure-$tag.log:"; tail -8 "configure-$tag.log" | sed 's/^/    /'; return 1; }
  cmake --build build -j "$NPROC" > "compile-$tag.log" 2>&1 \
    || { log "compile failed ($1), see compile-$tag.log:"; grep -m6 -iE "error|undefined" "compile-$tag.log" | sed 's/^/    /'; return 1; }
  ./build/speccosmo --version > /dev/null 2>&1 || { log "built binary does not run ($1)"; return 1; }
  return 0
}

try_modules() {
  type module >/dev/null 2>&1 || { log "no module system"; [ "$MODULES" = none ] || return 1; }
  local loaded=""
  if [ "$MODULES" != none ]; then
    if [ "$MODULES" != auto ]; then
      module load $MODULES || return 1; loaded="$MODULES"
    else
      for re in 'cmake' 'gcc|gnu[0-9]*|prgenv-gnu' 'openmpi|mpich|mvapich2?|impi|intel-mpi' 'fftw|fftw3|fftw-mpi' 'hdf5|hdf5-serial|cray-hdf5' ; do
        m="$(pick "$re")"; [ -n "$m" ] && module load "$m" 2>/dev/null && loaded="$loaded $m"
      done
      if [ "$WANT_CUDA" = 1 ]; then m="$(pick 'cuda|cudatoolkit|nvhpc')"; [ -n "$m" ] && module load "$m" && loaded="$loaded $m"; fi
    fi
  fi
  for c in mpicc mpicxx mpifort cmake python3; do command -v $c >/dev/null 2>&1 || { log "missing $c after loading:$loaded"; return 1; }; done
  [ -n "$(find_fftw)" ] || { log "FFTW with MPI (fftw3-mpi.h) not found after loading:$loaded"; return 1; }
  configure_and_build "modules:${loaded:- none}" modules || return 1
  { echo "# SpecCosmo runtime environment (cluster modules)"
    [ -n "$loaded" ] && echo "module load$loaded"
    echo "export FFTW_DIR=${FFTW_DIR:-}"; } > env.sh
  STRATEGY="modules"; DETAIL="${loaded:-system compilers and libraries}"
}

try_conda() {
  local arch; arch="$(uname -m)"; case "$arch" in x86_64) plat=linux-64;; aarch64) plat=linux-aarch64;; ppc64le) plat=linux-ppc64le;; *) log "unsupported arch $arch"; return 1;; esac
  local tc="$CACHE/toolchains/conda-openmpi5-$plat"; [ "$WANT_CUDA" = 1 ] && tc="$tc-cuda"
  if [ ! -f "$tc/.complete" ]; then
    command -v curl >/dev/null 2>&1 || { log "curl missing"; return 1; }
    mkdir -p "$CACHE/toolchains/bin"
    if [ ! -x "$CACHE/toolchains/bin/micromamba" ]; then
      log "downloading micromamba ($plat)"
      curl -fsSL "https://micro.mamba.pm/api/micromamba/$plat/latest" | tar -xj -C "$CACHE/toolchains" bin/micromamba || { log "micromamba download failed (no internet?)"; return 1; }
    fi
    log "creating conda-forge toolchain in $tc (one time, a few minutes)"
    local pk="c-compiler cxx-compiler fortran-compiler openmpi=5 fftw=*=mpi_openmpi* hdf5=*=nompi* cmake make python"
    if [ "$WANT_CUDA" = 1 ]; then
      pk="$pk cuda-nvcc cuda-cudart-dev libcufft-dev"
      # not newer than the driver supports (when the driver is visible here)
      local cv; cv="$(nvidia-smi 2>/dev/null | grep -o 'CUDA Version: [0-9]*\.[0-9]*' | awk '{print $3}')"
      [ -n "$cv" ] && pk="$pk cuda-version=$cv"
    fi
    MAMBA_ROOT_PREFIX="$CACHE/toolchains/mamba" "$CACHE/toolchains/bin/micromamba" create -y -q -p "$tc" -c conda-forge $pk > "$RT/conda.log" 2>&1 \
      || { log "conda toolchain failed"; tail -5 "$RT/conda.log"; return 1; }
    touch "$tc/.complete"
  fi
  export PATH="$tc/bin:$PATH" CONDA_PREFIX="$tc" HDF5_DIR="$tc"
  configure_and_build "conda" conda || return 1
  { echo "# SpecCosmo runtime environment (private conda-forge toolchain)"
    echo "export PATH=\"$tc/bin:\$PATH\""
    echo "export OMPI_MCA_rmaps_base_oversubscribe=\${OMPI_MCA_rmaps_base_oversubscribe:-0}"; } > env.sh
  STRATEGY="conda"; DETAIL="$tc"
}

try_bundle() {
  [ -f "$RT/bundle.tar.gz" ] || { log "no prebuilt bundle uploaded"; return 1; }
  mkdir -p bundle && tar -xzf bundle.tar.gz -C bundle || return 1
  [ -x bundle/bin/conda-unpack ] && bundle/bin/conda-unpack
  mkdir -p build && cp bundle/bin/speccosmo build/speccosmo
  build/speccosmo --version >/dev/null 2>&1 || { log "bundle binary does not run here"; return 1; }
  { echo "# SpecCosmo runtime environment (prebuilt bundle)"
    echo "export PATH=\"$RT/bundle/bin:\$PATH\" OPAL_PREFIX=\"$RT/bundle\" PRTE_PREFIX=\"$RT/bundle\" PMIX_PREFIX=\"$RT/bundle\""; } > env.sh
  STRATEGY="bundle"; DETAIL="$RT/bundle"
}

STRATEGY=""; DETAIL=""
case "$TOOLCHAIN" in
  modules) try_modules ;;
  conda) try_conda ;;
  bundle) try_bundle ;;
  *) try_modules || try_conda || try_bundle ;;
esac
[ -n "$STRATEGY" ] || { log "FAILED: no toolchain worked"; exit 1; }
MPIV="$(mpirun --version 2>&1 | head -1)"
CUDA=0; grep -q "^CMAKE_CUDA_COMPILER:[A-Z]*=/" build/CMakeCache.txt 2>/dev/null && CUDA=1
printf '{"strategy": "%s", "detail": "%s", "mpi": "%s", "cuda": %s, "host": "%s", "built": "%s"}\n' \
  "$STRATEGY" "$DETAIL" "$(echo "$MPIV" | tr -d '"')" "$CUDA" "$(hostname)" "$(date -u +%FT%TZ)" > build-info.json
touch .complete
log "OK: $STRATEGY $DETAIL"
cat build-info.json
'''


def ensure_runtime(profile, info=None, want_cuda=False, log=print, bundle_path=None):
    """Upload and build the runtime on the remote if this source digest is not there yet.
    Returns (runtime_dir, build_info)."""
    info = info or probe(profile)
    rid, archive = runtime_package()
    if want_cuda:
        rid += "-cuda"
    cache = info["workdir"] + "/.speccosmo/runtimes"
    rt = "%s/%s" % (cache, rid)
    r = Remote(profile)
    state = r.run("if [ -f %s/.complete ]; then cat %s/build-info.json; elif [ -d %s/lock ]; then echo LOCKED $(cat %s/lock/owner 2>/dev/null); else echo MISSING; fi"
                  % ((_q(rt),) * 4), timeout=60)
    if state.startswith("{"):
        return rt, json.loads(state)
    if state.startswith("LOCKED"):
        raise RemoteError("another client is building %s on %s right now (%s); try again in a few minutes, "
                          "or remove %s/lock if that build died" % (rid, profile["host"], state[7:], rt))
    log("uploading SpecCosmo source %s (%.1f MB) to %s" % (rid, len(archive) / 1e6, profile["host"]))
    owner = "%s pid %d %s" % (os.uname().nodename, os.getpid(), time.strftime("%FT%T"))
    r.run("mkdir -p %s && mkdir %s/lock && echo %s > %s/lock/owner" % (_q(rt), _q(rt), shlex.quote(owner), _q(rt)), timeout=60)
    try:
        r.upload_tar(archive, rt)
        if bundle_path:
            with open(bundle_path, "rb") as fh:
                r.put_file(fh.read(), rt + "/bundle.tar.gz")
        log("building on %s (first use of this version; several minutes)" % profile["host"])
        out = r.run("cd %s && bash build.sh %s %s %d" % (_q(rt), shlex.quote(profile["toolchain"]),
                                                          shlex.quote(profile["modules"] or "auto"), 1 if want_cuda else 0),
                    timeout=7200, check=False)
        for line in out.splitlines():
            if line.startswith("[speccosmo-build]"):
                log(line[len("[speccosmo-build] "):])
        bi = out.strip().splitlines()[-1] if out.strip() else ""
        if not bi.startswith("{"):
            raise RemoteError("remote build failed on %s; logs are in %s (configure-*.log, compile-*.log, conda.log)\n%s"
                              % (profile["host"], rt, out[-1500:]))
        return rt, json.loads(bi)
    finally:
        r.run("rm -rf %s/lock" % _q(rt), timeout=60, check=False)


# ----------------------------------------------------------------------------- jobs
def _par_value(text, key):
    """The value of the last assignment of key; "IO::x" also matches the "IOUtil::x" spelling."""
    k = re.escape(key)
    if key.lower().startswith("io::"):
        k = r"IO(?:Util)?::" + re.escape(key[4:])
    ms = re.findall(r"(?im)^\s*%s\s*=\s*\"?([^\"\n#]*)\"?" % k, text)
    return ms[-1].strip() if ms else None


def _walltime_minutes(wt):
    """Slurm wall-time formats: M, M:S, H:M:S, D-H, D-H:M, D-H:M:S."""
    parts = [int(x) for x in wt.replace("-", ":").split(":")]
    if "-" not in wt and len(parts) == 1:
        return float(parts[0])
    if "-" not in wt and len(parts) == 2:
        return parts[0] + parts[1] / 60.0
    if "-" in wt:  # D-H[:M[:S]]
        d, rest = parts[0], parts[1:]
        parts = [d * 24 + rest[0]] + rest[1:] + [0] * (3 - len(rest))
    while len(parts) < 3:
        parts = [0] + parts
    return parts[0] * 60 + parts[1] + parts[2] / 60.0


def job_script(profile, info, job, rt, build_info):
    sched = info["scheduler"]
    L = ["#!/bin/bash -l"]
    name = "sc-" + job["tag"]
    if sched == "slurm":
        L += ["#SBATCH --job-name=%s" % name, "#SBATCH --output=job.out", "#SBATCH --nodes=%d" % job["nodes"],
              "#SBATCH --ntasks=%d" % job["nprocs"], "#SBATCH --time=%s" % job["walltime"]]
        for k in ("partition", "account", "qos"):
            if job.get(k):
                L.append("#SBATCH --%s=%s" % (k, job[k]))
        if job.get("gpus"):
            L.append("#SBATCH --gpus-per-node=%s" % job["gpus"])
    elif sched == "pbs":
        per = -(-job["nprocs"] // job["nodes"])
        sel = "select=%d:ncpus=%d:mpiprocs=%d" % (job["nodes"], per, per)
        if job.get("gpus"):
            sel += ":ngpus=%s" % job["gpus"]
        L += ["#PBS -N %s" % name, "#PBS -l %s" % sel, "#PBS -l walltime=%s" % job["walltime"], "#PBS -j oe",
              "#PBS -o job.out"]
        if job.get("partition"):
            L.append("#PBS -q %s" % job["partition"])
        if job.get("account"):
            L.append("#PBS -A %s" % job["account"])
    L += ["", "cd %s" % shlex.quote(job["run_dir"]), "date -u +%s > .started", profile.get("setup") or "",
          "source %s/env.sh" % shlex.quote(rt),
          # cloud GPU containers often log in as root, which Open MPI refuses without these
          '[ "$(id -u)" = 0 ] && export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1']
    exe = "%s/build/speccosmo" % rt
    launcher = profile.get("launcher", "auto")
    if launcher == "srun" and sched == "slurm":
        run = "srun %s run.par" % shlex.quote(exe)
    elif job["nprocs"] == 1 and sched == "direct":
        run = "%s run.par" % shlex.quote(exe)
    else:
        # Open MPI binds each process to a core by default; under Slurm on hyperthreaded nodes
        # (CPUs = 2 x cores) "--ntasks=N" then asks for more cores than the allocation has and
        # mpirun refuses to start. Binding off lets the kernel place the processes.
        L.append('SC_BIND=""; mpirun --version 2>&1 | grep -q "Open MPI" && SC_BIND="--bind-to none"')
        run = "mpirun $SC_BIND -np %d %s run.par" % (job["nprocs"], shlex.quote(exe))
    L += ["echo \"[speccosmo] $(hostname) $(date -u +%FT%TZ): " + run.replace('"', '\\"') + "\"", run,
          "echo $? > .exit", ""]
    return "\n".join(L)


def submit(profile_name, par_path, nprocs=1, nodes=1, walltime="01:00:00", partition=None, account=None, qos=None,
           gpus=None, name=None, log=print, recover_from=None, bundle_path=None, par_text=None):
    """par_text, if given, is used instead of reading par_path (resume: the remote run.par)."""
    profile = get_profile(profile_name)
    info = probe(profile)
    if gpus is None and str(profile.get("gpus", "auto")) == "auto" and info.get("scheduler") == "direct" \
            and int(info.get("gpus") or 0) > 0:
        gpus = "1"  # a single machine with an NVIDIA GPU: use it
        log("found %s NVIDIA GPU(s) on %s; building with GPU support" % (info.get("gpus"), profile["host"]))
    want_cuda = bool(gpus) and str(gpus) not in ("0", "none", "auto")
    rt, build_info = ensure_runtime(profile, info, want_cuda=want_cuda, log=log, bundle_path=bundle_path)
    if par_text is None:
        with open(par_path) as fh:
            par = fh.read()
    else:
        par = par_text
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", name or os.path.splitext(os.path.basename(par_path))[0])
    tag = "%s-%s" % (stamp, secrets.token_hex(3))
    run_dir = "%s/runs/%s-%s" % (info["workdir"], base, tag)
    # stop cleanly (with a checkpoint if enabled) ten minutes before the wall-time limit
    extra = ["", "# added by SpecCosmo remote submission"]
    wt_min = _walltime_minutes(walltime)
    if info["scheduler"] != "direct" and wt_min > 20:
        extra.append("Cactus::max_runtime = %d" % int(wt_min - 10))
        # max_runtime only counts with terminate = runtime/any; iteration (the default), time and either
        # become "any", which still stops at their own criterion
        term = (_par_value(par, "Cactus::terminate") or "iteration").lower()
        if term in ("iteration", "time", "either"):
            extra.append('Cactus::terminate = "any"')
    if recover_from:
        extra += ['IO::recover = "auto"', 'IO::recover_dir = "%s"' % recover_from]
    par_text = par.rstrip("\n") + "\n" + "\n".join(extra) + "\n"
    out_dir = (_par_value(par_text, "IO::out_dir") or "$parfile").replace("$parfile", "run")
    job = {"id": "%s-%s" % (profile_name, tag), "tag": tag, "profile": profile_name, "host": profile["host"],
           "name": base, "par": os.path.abspath(par_path), "run_dir": run_dir, "out_dir": out_dir,
           "nprocs": int(nprocs), "nodes": int(nodes), "walltime": walltime,
           "partition": partition or profile.get("partition"), "account": account or profile.get("account"),
           "qos": qos or profile.get("qos"), "gpus": gpus if want_cuda else None,
           "scheduler": info["scheduler"], "runtime": rt, "build": build_info,
           "submitted": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           "state": "SUBMITTING", "sched_id": None, "recover_from": recover_from}
    r = Remote(profile)
    r.put_file(par_text, run_dir + "/run.par")
    r.put_file(job_script(profile, info, job, rt, build_info), run_dir + "/job.sh")
    update_job(job)  # recorded before submission, so a lost connection can be reconciled by tag
    try:
        if info["scheduler"] == "slurm":
            out = r.run("cd %s && sbatch --parsable job.sh" % _q(run_dir), timeout=120)
            job["sched_id"] = out.strip().splitlines()[-1].split(";")[0]
        elif info["scheduler"] == "pbs":
            out = r.run("cd %s && qsub job.sh" % _q(run_dir), timeout=120)
            job["sched_id"] = out.strip().splitlines()[-1]
        else:
            out = r.run("cd %s && nohup setsid bash job.sh > job.out 2>&1 < /dev/null & echo $! > job.pid; cat job.pid"
                        % _q(run_dir), timeout=60)
            job["sched_id"] = out.strip().splitlines()[-1]
        job["state"] = "SUBMITTED"
    except RemoteError as e:
        job["state"] = "SUBMISSION_UNKNOWN"
        job["error"] = str(e)[-500:]
        update_job(job)
        raise
    update_job(job)
    log("submitted %s on %s (%s id %s)" % (job["id"], profile["host"], info["scheduler"], job["sched_id"]))
    return job


STATUS_SCRIPT = r'''
cd @RUNDIR@ 2>/dev/null || { echo "rundir=missing"; exit 0; }
echo "started=$(cat .started 2>/dev/null)"; echo "exit=$(cat .exit 2>/dev/null)"
case @SCHED@ in
  slurm) [ -n "@SID@" ] && echo "sched=$(squeue -h -j @SID@ -o %T 2>/dev/null)";
         [ -n "@SID@" ] && echo "acct=$(sacct -n -X -j @SID@ -o State 2>/dev/null | head -1 | tr -d ' ')";
         [ -z "@SID@" ] && echo "byname=$(squeue -h -n @NAME@ -o %i 2>/dev/null | head -1)" ;;
  pbs)   [ -n "@SID@" ] && echo "sched=$(qstat -f @SID@ 2>/dev/null | awk -F'= ' '/job_state/ {print $2}')" ;;
  direct) [ -f job.pid ] && kill -0 "$(cat job.pid)" 2>/dev/null && echo "sched=RUNNING" ;;
esac
f=job.out
echo "last=$(grep -E '^ +[0-9]+ +[-0-9.e+]+ +\|' $f 2>/dev/null | tail -1 | awk '{print $1" "$2}')"
grep -q 'evolution finished' $f 2>/dev/null && echo "finished=$(grep 'evolution finished' $f | tail -1)"
echo "size_kb=$(du -sk @OUTDIR@ 2>/dev/null | cut -f1)"
'''


def status(job_id):
    job = get_job(job_id)
    profile = get_profile(job["profile"])
    # one pass, so that a value containing another token (a par file named SIDM.par) stays intact
    subst = {"@RUNDIR@": _q(job["run_dir"]), "@SCHED@": job["scheduler"], "@SID@": job.get("sched_id") or "",
             "@NAME@": "sc-" + job["tag"], "@OUTDIR@": shlex.quote(job["out_dir"])}
    s = re.sub(r"@(RUNDIR|SCHED|SID|NAME|OUTDIR)@", lambda m: subst[m.group(0)], STATUS_SCRIPT)
    out = Remote(profile).run(s, timeout=60)
    kv = dict(l.split("=", 1) for l in out.splitlines() if "=" in l)
    fields = {}
    if kv.get("byname") and not job.get("sched_id"):  # reconcile a submission whose answer was lost
        fields["sched_id"] = job["sched_id"] = kv["byname"]
    sched = (kv.get("sched") or "").upper()
    if kv.get("rundir") == "missing":
        state = "MISSING"
    elif sched in ("PENDING", "CONFIGURING", "Q", "H", "W"):
        state = "QUEUED"
    elif sched in ("RUNNING", "COMPLETING", "R", "E"):
        state = "RUNNING"
    elif kv.get("exit", "") != "":
        state = "COMPLETED" if kv["exit"] == "0" else "FAILED (exit %s)" % kv["exit"]
    elif kv.get("acct"):
        state = kv["acct"]
    elif job.get("state", "").startswith("CANCEL"):
        state = "CANCELLED"
    elif kv.get("started"):
        state = "ENDED (cancelled or out of time)"
    elif job.get("state") in ("SUBMITTED", "SUBMISSION_UNKNOWN", "QUEUED"):
        state = "NOT STARTED (cancelled?)" if job.get("sched_id") else job["state"]
    else:
        state = job.get("state", "?")
    fields.update(state=state, progress=kv.get("last", ""), output_kb=kv.get("size_kb", ""),
                  checked=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
    return merge_job(job_id, fields)


def log_tail(job_id, lines=60):
    job = get_job(job_id)
    return Remote(get_profile(job["profile"])).run("tail -n %d %s/job.out 2>/dev/null || echo '(no output yet)'"
                                                   % (int(lines), _q(job["run_dir"])), timeout=60)


def stop(job_id):
    """Ask the run to stop cleanly after the current step (writes a checkpoint if enabled)."""
    job = get_job(job_id)
    Remote(get_profile(job["profile"])).run("mkdir -p %s/%s && touch %s/%s/STOP" % (
        _q(job["run_dir"]), shlex.quote(job["out_dir"]), _q(job["run_dir"]), shlex.quote(job["out_dir"])), timeout=60)
    return "stop requested"


def cancel(job_id):
    job = get_job(job_id)
    r = Remote(get_profile(job["profile"]))
    sid = job.get("sched_id")
    if job["scheduler"] == "slurm":
        r.run("scancel %s" % shlex.quote(sid) if sid else "scancel -n sc-%s" % job["tag"], timeout=60)
    elif job["scheduler"] == "pbs" and sid:
        r.run("qdel %s" % shlex.quote(sid), timeout=60)
    elif sid:
        r.run("kill -TERM -- -%s 2>/dev/null || kill -TERM %s" % (int(sid), int(sid)), timeout=60, check=False)
    job["state"] = "CANCEL_REQUESTED"
    update_job(job)
    return "cancel requested"


def fetch(job_id, dest=None, include_checkpoints=False, include_hdf5=True, log=print):
    job = get_job(job_id)
    dest = dest or os.path.join(os.path.dirname(job["par"]), "remote-results", job["id"])
    ex = []
    if not include_checkpoints:
        ex += ["*/checkpoint.*.h5", "./checkpoints", "*/cp"]
    if not include_hdf5:
        ex += ["*.h5"]
    log("downloading %s:%s to %s" % (job["host"], job["run_dir"], dest))
    Remote(get_profile(job["profile"])).download_dir(job["run_dir"], dest, excludes=ex)
    job["fetched_to"] = dest
    update_job(job)
    return dest


# ----------------------------------------------------------------------------- analysis in place
ANALYZE_SCRIPT = os.path.join(HERE, "speccosmo_analyze.py")


def _analyze(job_id, *args, timeout=300):
    """Run speccosmo_analyze.py on the computer that holds the job's output (sent on stdin, nothing
    is installed there) and return its text output. Only the reduced result travels."""
    job = get_job(job_id)
    with open(ANALYZE_SCRIPT, "rb") as fh:
        code = fh.read()
    argv = " ".join([_q(job["run_dir"]), shlex.quote(job["out_dir"])] + [shlex.quote(str(a)) for a in args[1:]])
    script = ('PY=$(command -v python3 || command -v python) || { echo "no python3 on this computer" >&2; exit 3; }\n'
              '"$PY" - %s %s' % (shlex.quote(args[0]), argv))
    return Remote(get_profile(job["profile"])).run(script, stdin_data=code, timeout=timeout)


def analyze_list(job_id):
    """The job's ASCII output files and their sizes, listed on the remote computer."""
    return json.loads(_analyze(job_id, "list"))


def analyze_get(job_id, name, maxpoints=2000):
    """One output file reduced on the remote computer (scalars decimated, last 1D block,
    at most 8 spectra), in the file's own format."""
    return _analyze(job_id, "get", name, int(maxpoints))


def analyze_summary(job_id):
    """Latest cosmology scalars, scale-factor printouts, progress and NaN warnings of a job."""
    return json.loads(_analyze(job_id, "summary"))


def resume(job_id, nprocs=None, walltime=None, log=print):
    """Start a new job that recovers from the latest checkpoint of an earlier one."""
    job = get_job(job_id)
    profile = get_profile(job["profile"])
    # the parameters the job actually ran with (the local .par may have been edited or deleted since)
    run_par = Remote(profile).run("cat %s/run.par" % _q(job["run_dir"]), timeout=60)
    # drop the lines an earlier submission added; submit() adds them again
    run_par = run_par.split("\n# added by SpecCosmo remote submission\n")[0]
    cp = _par_value(run_par, "IO::checkpoint_dir") or "$parfile"  # the runtime's default
    cp = cp.replace("$parfile", "run")
    cp_dir = cp if cp.startswith("/") else "%s/%s" % (job["run_dir"], cp)
    return submit(job["profile"], job["par"], nprocs=nprocs or job["nprocs"], nodes=job["nodes"],
                  walltime=walltime or job["walltime"], partition=job.get("partition"), account=job.get("account"),
                  qos=job.get("qos"), gpus=job.get("gpus"), name=job["name"], log=log, recover_from=cp_dir,
                  par_text=run_par)


# ----------------------------------------------------------------------------- command line
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("add", help="add or update a remote computer")
    a.add_argument("name"); a.add_argument("host")
    for k in PROFILE_DEFAULTS:
        if k != "host":
            a.add_argument("--" + k.replace("_", "-"), dest=k)
    sub.add_parser("list")
    for c in ("probe", "remove"):
        sub.add_parser(c).add_argument("name")
    bp = sub.add_parser("build")
    bp.add_argument("name"); bp.add_argument("--gpu", action="store_true", help="build with NVIDIA GPU support")
    s = sub.add_parser("submit")
    s.add_argument("name"); s.add_argument("par")
    s.add_argument("--nprocs", type=int, default=1); s.add_argument("--nodes", type=int, default=1)
    s.add_argument("--walltime", default="01:00:00"); s.add_argument("--partition"); s.add_argument("--account")
    s.add_argument("--qos"); s.add_argument("--gpus"); s.add_argument("--job-name"); s.add_argument("--bundle")
    sub.add_parser("jobs")
    for c in ("status", "log", "stop", "cancel", "resume"):
        sub.add_parser(c).add_argument("job")
    f = sub.add_parser("fetch")
    f.add_argument("job"); f.add_argument("dest", nargs="?"); f.add_argument("--checkpoints", action="store_true")
    f.add_argument("--no-hdf5", action="store_true")
    an = sub.add_parser("analyze", help="analyze a job's output on the remote computer, without downloading it")
    an.add_argument("job"); an.add_argument("what", nargs="?", default="summary", choices=("summary", "list", "get"))
    an.add_argument("name", nargs="?", help="output file for 'get', e.g. scale_output.average.asc")
    an.add_argument("--max-points", type=int, default=2000)
    args = ap.parse_args(argv)
    try:
        if args.cmd == "add":
            fields = {k: getattr(args, k) for k in PROFILE_DEFAULTS if k != "host"}
            p = save_profile(args.name, host=args.host, **fields)
            print(json.dumps(p, indent=1))
        elif args.cmd == "list":
            for n, p in sorted(profiles().items()):
                print("%-16s %s  (%s)" % (n, p.get("host"), p.get("scheduler", "auto")))
        elif args.cmd == "remove":
            delete_profile(args.name)
        elif args.cmd == "probe":
            print(describe(probe(get_profile(args.name))))
        elif args.cmd == "build":
            rt, bi = ensure_runtime(get_profile(args.name), want_cuda=args.gpu)
            print(rt); print(json.dumps(bi, indent=1))
        elif args.cmd == "submit":
            job = submit(args.name, args.par, args.nprocs, args.nodes, args.walltime, args.partition, args.account,
                         args.qos, args.gpus, args.job_name, bundle_path=args.bundle)
            print(job["id"])
        elif args.cmd == "jobs":
            for j in jobs():
                print("%-40s %-8s %-24s %s" % (j["id"], j.get("sched_id") or "-", j.get("state", ""), j.get("progress", "")))
        elif args.cmd == "status":
            j = status(args.job)
            print("%s: %s  last step: %s  output: %s kB" % (j["id"], j["state"], j.get("progress") or "-", j.get("output_kb") or "0"))
        elif args.cmd == "log":
            print(log_tail(args.job))
        elif args.cmd == "stop":
            print(stop(args.job))
        elif args.cmd == "cancel":
            print(cancel(args.job))
        elif args.cmd == "fetch":
            print(fetch(args.job, args.dest, include_checkpoints=args.checkpoints, include_hdf5=not args.no_hdf5))
        elif args.cmd == "resume":
            print(resume(args.job)["id"])
        elif args.cmd == "analyze":
            if args.what == "summary":
                print(format_summary(analyze_summary(args.job), args.job))
            elif args.what == "list":
                r = analyze_list(args.job)
                for n, size in r["files"]:
                    print("%10d  %s" % (size, n))
                print("%d ASCII files, %d HDF5 files in %s" % (len(r["files"]), r["hdf5_files"], r["outdir"]))
            else:
                if not args.name:
                    ap.error("analyze JOB get needs a file name")
                print(analyze_get(args.job, args.name, args.max_points))
    except RemoteError as e:
        print("error: %s" % e, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
