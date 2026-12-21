#!/usr/bin/env python3
"""Reduce SpecCosmo ASCII output where it lies, so that only small summaries travel.

The GUI pipes this file over ssh to `python3 -` on a remote computer (see analyze_* in
speccosmo_remote.py) and runs it locally for local output, so it must run on any Python 3.6+
with the standard library only.

    speccosmo_analyze.py list RUNDIR OUTDIR
        JSON: the ASCII output files (scalar, 1D, spectra) with sizes, plus HDF5 file count.
    speccosmo_analyze.py get RUNDIR OUTDIR NAME [MAXPOINTS]
        The file NAME reduced, in its own format: scalar files decimated to at most MAXPOINTS rows
        (default 2000; the first and last rows are always kept), 1D files only their last output
        block, spectra at most 8 output times.
    speccosmo_analyze.py summary RUNDIR OUTDIR
        JSON: the latest value of the main cosmology scalars, the scale factor / age printouts and
        the step progress from job.out (or the newest *.log / *.out), NaN warnings, output size.
"""
import json
import os
import re
import sys

MAXPOINTS = 2000
MAXSPECTRA = 8
# label, file
SUMMARY_VARS = (
    ("scale factor", "scale_output.average.asc"),
    ("age (s)", "univ_age.average.asc"),
    ("background age (s)", "univ_age_bg.average.asc"),
    ("age check", "age_check.average.asc"),
    ("Hubble rate", "HH_out_avg.average.asc"),
    ("max fluid speed (vmag_max)", "vv_mag.maximum.asc"),
    ("density contrast min", "rho_out_frac.minimum.asc"),
    ("density contrast max", "rho_out_frac.maximum.asc"),
    ("dark-matter contrast max", "rho_dark_frac.maximum.asc"),
    ("dT/T rms", "temp_out_frac.norm2.asc"),
    ("max |B|", "bb_mag.maximum.asc"),
    ("GW energy density", "gw_energy_density.average.asc"),
)
STEP_LINE = re.compile(r"^ +(\d+) +[-0-9.eE+]+ +\|")


def _inside(outdir, name):
    path = os.path.normpath(os.path.join(outdir, name))
    root = os.path.normpath(outdir)
    if name.startswith("/") or ".." in name.split("/") or not (path == root or path.startswith(root + os.sep)):
        raise SystemExit("refusing a path outside the output directory: %s" % name)
    return path


def kind_of(name):
    """scalar, 1d, spectrum, or skip: 2D/3D ASCII output (too large to send) and cosmology.asc (the
    same quantities as scale_output and univ_age, in 8 columns)."""
    if name.endswith(".spectrum.asc"):
        return "spectrum"
    base = os.path.basename(name)
    if base == "cosmology.asc":
        return "skip"
    parts = base.rsplit(".", 2)
    if len(parts) == 3 and parts[1] in ("x", "y", "z", "d"):
        return "1d"
    if len(parts) == 3 and parts[1] in ("xy", "xz", "yz", "xyz"):
        return "skip"
    return "scalar"


def list_files(rundir, outdir):
    out = os.path.join(rundir, outdir)
    files, h5, skipped = [], 0, 0
    if os.path.isdir(out):
        for n in sorted(os.listdir(out)):
            p = os.path.join(out, n)
            if n.endswith(".asc") and os.path.isfile(p):
                if kind_of(n) == "skip":
                    skipped += 1
                else:
                    files.append([n, os.path.getsize(p)])
            elif n.endswith(".h5"):
                h5 += 1
        sd = os.path.join(out, "spectra")
        if os.path.isdir(sd):
            for n in sorted(os.listdir(sd)):
                if n.endswith(".spectrum.asc"):
                    files.append(["spectra/" + n, os.path.getsize(os.path.join(sd, n))])
    return {"outdir": out, "exists": os.path.isdir(out), "files": files, "hdf5_files": h5,
            "skipped_2d_3d": skipped}


def _tail_line(path, maxbytes=65536):
    """Last data line of a text file, reading only its end."""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, 2)
            size = fh.tell()
            fh.seek(max(0, size - maxbytes))
            lines = fh.read().decode(errors="replace").splitlines()
    except OSError:
        return None
    for line in reversed(lines):
        if line.strip() and not line.startswith("#"):
            return line.split()
    return None


def _lines(path):
    with open(path, errors="replace") as fh:
        for line in fh:
            yield line.rstrip("\n")


def reduce_file(rundir, outdir, name, maxpoints=MAXPOINTS):
    """Stream the file (outputs can be large); keep only what one plot needs."""
    path = _inside(os.path.join(rundir, outdir), name)
    kind = kind_of(name)
    if kind == "skip":
        raise SystemExit("%s is 2D/3D output or cosmology.asc: not reduced here (open it after downloading)" % name)
    maxpoints = max(2, int(maxpoints))
    header = []
    for line in _lines(path):
        if line.startswith("#") and not line.startswith("# iteration"):
            header.append(line)
        else:
            break
    if kind == "spectrum":
        nblocks = sum(1 for l in _lines(path) if l.startswith("# iteration"))
        if nblocks > MAXSPECTRA:
            step = (nblocks - 1) / float(MAXSPECTRA - 1)
            want = set(int(round(i * step)) for i in range(MAXSPECTRA))
        else:
            want = set(range(nblocks))
        kept, b = [], -1
        for l in _lines(path):
            if l.startswith("# iteration"):
                b += 1
            if b in want:
                kept.append(l)
        note = "# speccosmo_analyze: %d of the output times" % len(want)
    elif kind == "1d":  # the last output block only
        kept = []
        for l in _lines(path):
            if l.startswith("# iteration"):
                kept = [l]
            elif kept or (l.strip() and not l.startswith("#") and not header):
                kept.append(l)
        note = "# speccosmo_analyze: last output block"
    else:  # scalar: iteration time value
        n, gap, prev = 0, None, None
        for l in _lines(path):
            if l.strip() and not l.startswith("#"):
                it = int(float(l.split()[0]))
                if prev is not None and it > prev and (gap is None or it - prev < gap):
                    gap = it - prev
                prev = it
                n += 1
        # keep iterations that are multiples of one stride, so that two scalar files with the same output
        # cadence keep the same rows (the GUI joins them by iteration); the last row is always kept
        stride = (gap or 1) * max(1, -(-n // (maxpoints - 1))) if n > maxpoints else 1
        kept, last = [], None
        for l in _lines(path):
            if l.strip() and not l.startswith("#"):
                last = l
                if int(float(l.split()[0])) % stride == 0:
                    kept.append(l)
        if last is not None and (not kept or kept[-1] is not last):
            kept.append(last)
        note = "# speccosmo_analyze: %d rows" % len(kept)
    return "\n".join(header + [note] + kept) + "\n"


def _log_file(rundir):
    """job.out (remote jobs) or run.log; nothing else, so an unrelated log is never read."""
    for n in ("job.out", "run.log"):
        if os.path.isfile(os.path.join(rundir, n)):
            return os.path.join(rundir, n)
    return None


def summary(rundir, outdir):
    out = os.path.join(rundir, outdir)
    res = {"outdir": out, "latest": [], "printouts": [], "iteration": None, "nan_warnings": 0,
           "finished": None, "log": None, "output_kb": 0}
    for label, fn in SUMMARY_VARS:
        row = _tail_line(os.path.join(out, fn))
        if row and len(row) >= 3:
            res["latest"].append([label, int(float(row[0])), row[2]])
    if os.path.isdir(out):
        for dp, _dn, fns in os.walk(out):
            for f in fns:
                try:
                    res["output_kb"] += os.path.getsize(os.path.join(dp, f)) // 1024
                except OSError:
                    pass
    log = _log_file(rundir)
    if log:
        res["log"] = log
        block = None
        with open(log, errors="replace") as fh:
            for line in fh:
                m = STEP_LINE.match(line)
                if m:
                    res["iteration"] = int(m.group(1))
                elif "NaN in" in line or re.search(r"NaNChecker(:(?!:)| stopped)", line):
                    res["nan_warnings"] += 1
                elif line.startswith(" Scale Factor ="):
                    block = [line.strip()]
                    res["printouts"].append(block)
                elif block is not None and line.startswith(" ") and "=" in line and len(block) < 12:
                    block.append(line.strip())
                else:
                    block = None
                if "evolution finished" in line:
                    res["finished"] = line.strip()
        res["printouts"] = res["printouts"][-4:]
    return res


def format_summary(s, title=""):
    """Human-readable text of a summary() result."""
    L = [title] if title else []
    L.append("output: %s (%.1f MB)" % (s["outdir"], s.get("output_kb", 0) / 1024.0))
    if s.get("iteration") is not None:
        L.append("last step printed: iteration %d" % s["iteration"])
    if s.get("finished"):
        L.append(s["finished"])
    if s.get("log"):
        L.append("NaN warnings in the log: %d" % s.get("nan_warnings", 0))
    else:
        L.append("no log file (job.out or run.log) found: progress and NaN warnings unknown")
    if s.get("latest"):
        L.append("")
        L.append("latest values (iteration):")
        for label, it, v in s["latest"]:
            L.append("  %-28s %-14s (%d)" % (label, v, it))
    for block in s.get("printouts", []):
        L.append("")
        L.extend("  " + line for line in block)
    return "\n".join(L)


def main(argv):
    if len(argv) < 3:
        raise SystemExit(__doc__)
    cmd, rundir, outdir = argv[0], os.path.expanduser(argv[1]), argv[2]
    if cmd == "list":
        print(json.dumps(list_files(rundir, outdir)))
    elif cmd == "get":
        sys.stdout.write(reduce_file(rundir, outdir, argv[3], int(argv[4]) if len(argv) > 4 else MAXPOINTS))
    elif cmd == "summary":
        print(json.dumps(summary(rundir, outdir)))
    else:
        raise SystemExit("unknown command %s" % cmd)


if __name__ == "__main__":
    main(sys.argv[1:])
