#!/usr/bin/env python3
"""SpecCosmo graphical front end.

Edit every simulation parameter in a form instead of a parameter file, run the
simulation locally (with MPI) while watching its output, or write a batch
script for a Linux cluster (SLURM or PBS/Torque).

The form is generated from the parameter schema that the build produces from
the thorns' param.ccl files, so new parameters appear automatically.  Parameter
files (.par) can still be loaded and saved; they stay compatible with Cactus.

Only the Python standard library (tkinter) is required.  If matplotlib is
installed, the "Results" tab can also plot scalar output.
"""
import json
import os
import queue
import re
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

# The app runs Python isolated (-I), which leaves this folder off sys.path.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import speccosmo_help
import speccosmo_scales as scales
try:
    import speccosmo_remote_gui
except Exception as _e:  # noqa: BLE001 - remote runs are optional
    speccosmo_remote_gui = None
    _REMOTE_IMPORT_ERROR = _e

APP = "SpecCosmo"
HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------
# locating the schema, the default parameter file and the executable
# ----------------------------------------------------------------------------

def _candidates(*rel):
    roots = [os.environ.get("SPECCOSMO_HOME", ""), os.path.join(HERE, ".."), os.path.join(HERE, "..", "..")]
    for r in roots:
        if r:
            for p in rel:
                yield os.path.normpath(os.path.join(r, p))


def find_schema():
    env = os.environ.get("SPECCOSMO_SCHEMA")
    if env and os.path.exists(env):
        return env
    for p in _candidates("build/generated/params_schema.json", "share/speccosmo/params_schema.json",
                         "params_schema.json", "generated/params_schema.json"):
        if os.path.exists(p):
            return p
    return None


def find_default_par():
    env = os.environ.get("SPECCOSMO_DEFAULT_PAR")
    if env and os.path.exists(env):
        return env
    for p in _candidates("examples/par/Biermann_VIZ_128_GRc.par",
                         "share/speccosmo/examples/par/Biermann_VIZ_128_GRc.par"):
        if os.path.exists(p):
            return p
    return None


def find_mpiexec():
    """The MPI launcher recorded by the build (must match the MPI library speccosmo uses)."""
    env = os.environ.get("SPECCOSMO_MPIEXEC")
    if env and os.path.exists(env):
        return env
    for p in _candidates("build/speccosmo_config.json", "share/speccosmo/speccosmo_config.json",
                         "speccosmo_config.json"):
        try:
            with open(p) as fh:
                m = json.load(fh).get("mpiexec")
            if m and os.path.exists(m):
                return m
        except (OSError, ValueError):
            pass
    return shutil.which("mpirun") or shutil.which("mpiexec") or "mpirun"


def find_executable():
    env = os.environ.get("SPECCOSMO_EXE")
    if env and os.path.exists(env):
        return env
    for p in _candidates("build/speccosmo", "bin/speccosmo", "../../bin/speccosmo"):
        if os.path.exists(p):
            return p
    return shutil.which("speccosmo") or "speccosmo"


# ----------------------------------------------------------------------------
# parameter model
# ----------------------------------------------------------------------------

# aliases used in parameter files: implementation names and common Cactus names
EXTRA_ALIASES = {"driver": "Carpet", "grid": "CartGrid3D", "io": "IOUtil", "ioscalar": "CarpetIOScalar",
                 "ioascii": "CarpetIOASCII", "iohdf5": "CarpetIOHDF5", "periodic": "PeriodicCarpet",
                 "time": "Time", "boundary": "Boundary", "cactus": "Cactus", "iobasic": "IOBasic"}

# thorns that are accepted (and preserved) in parameter files but have no effect
IGNORED_THORNS = {"systemstatistics", "coordbase", "initbase", "symbase", "localinterp", "localinterp2",
                  "carpetinterp", "carpetinterp2", "carpetslab", "carpetreduce", "localreduce", "vectors",
                  "timerreport", "timers", "hdf5", "zlib", "mpi", "loopcontrol", "carpetmask",
                  "terminationtrigger", "formaline", "nice", "spacemask", "dissipation"}

ACTIVE_THORNS = ("SystemStatistics slab boundary cartgrid3d coordbase ioutil initbase vectors carpet carpetreduce "
                 "carpetioascii carpetiobasic carpetiohdf5 carpetioscalar carpetinterp2 carpetlib carpetregrid2 "
                 "carpetslab periodiccarpet timers localinterp2 localreduce mol symbase time nanchecker "
                 "mhd_analysis mhd_init specgrmhd mpi hdf5 zlib")


class Param:
    def __init__(self, thorn, d):
        self.thorn = thorn
        self.name = d["name"]
        self.type = d["type"]
        self.default = d.get("default", "")
        self.desc = d.get("description", "")
        self.ranges = d.get("ranges", [])
        self.steerable = d.get("steerable", "never")
        self.access = d.get("access", "private")
        self.accumulator = d.get("accumulator", False)

    @property
    def key(self):
        return "%s::%s" % (self.thorn, self.name)

    def keywords(self):
        return [r["range"] for r in self.ranges]

    def normalize(self, v):
        v = str(v).strip()
        if self.type == "BOOLEAN":
            return "yes" if v.lower() in ("yes", "true", "1", "y", "t", "on") else "no"
        if self.type == "KEYWORD":
            for k in self.keywords():
                if k.lower() == v.lower():
                    return k
        return v

    def check(self, v):
        """Return an error message or None."""
        v = str(v).strip()
        if self.type == "BOOLEAN":
            if v.lower() not in ("yes", "no", "true", "false", "1", "0", "y", "n", "t", "f", "on", "off"):
                return "must be yes or no"
            return None
        if self.type == "KEYWORD":
            if self.ranges and v.lower() not in [k.lower() for k in self.keywords()]:
                return "must be one of: " + ", ".join(self.keywords())
            return None
        if self.type in ("INT", "REAL"):
            try:
                x = float(v.replace("d", "e").replace("D", "e"))
                if self.type == "INT" and x != int(x):
                    return "must be an integer"
            except ValueError:
                return "must be a number"
            if not self.ranges:
                return None
            for r in self.ranges:
                if in_range(x, r["range"]):
                    return None
            return "outside the allowed range(s): " + "; ".join(r["range"] for r in self.ranges)
        if self.type == "STRING" and self.ranges:
            for r in self.ranges:
                pat = r["range"]
                if pat in ("", ".*") or re.search(pat, v):
                    return None
            return "does not match the allowed pattern(s)"
        return None

    def format(self, v):
        if self.type in ("KEYWORD", "STRING", "BOOLEAN"):
            v = str(v)
            if '"' in v:
                return "'" + v + "'" if "'" not in v else '"' + v.replace('"', "'") + '"'
            return '"' + v + '"'
        return str(v)


def in_range(x, rng):
    rng = rng.strip()
    if rng in ("", "*", ":"):
        return True
    m = re.match(r"^([\[\(]?)\s*([^:]*?)\s*(?::\s*([^:]*?)\s*(?::\s*([^\]\)]*?))?)?\s*([\]\)]?)$", rng)
    if not m:
        return True
    lo_br, lo, hi, _step, hi_br = m.groups()
    if hi is None:  # a single value
        try:
            return x == float(lo)
        except ValueError:
            return True
    def num(s):
        s = s.strip()
        if s in ("", "*"):
            return None
        try:
            return float(s.replace("d", "e").replace("D", "e"))
        except ValueError:
            return None
    a, b = num(lo), num(hi)
    if a is not None and (x < a or (lo_br == "(" and x == a)):
        return False
    if b is not None and (x > b or (hi_br == ")" and x == b)):
        return False
    return True


class Model:
    def __init__(self, schema):
        self.thorns = []
        self.params = {}            # key (lower) -> Param
        self.by_thorn = {}
        self.groups = []            # "IMPL::group" names for output pickers
        self.group_vars = {}
        self.alias = dict((k.lower(), v) for k, v in EXTRA_ALIASES.items())
        for t in schema["thorns"]:
            name = t["thorn"]
            self.thorns.append(t)
            self.alias[name.lower()] = name
            self.alias.setdefault(t.get("implementation", name).lower(), name)
            plist = []
            for d in t["params"]:
                if d.get("access") == "shared":
                    continue
                p = Param(name, d)
                self.params[p.key.lower()] = p
                plist.append(p)
            self.by_thorn[name] = plist
            for g in t.get("groups", []):
                if g.get("access") == "private":
                    continue
                gname = "%s::%s" % (t.get("implementation", name), g["name"])
                self.groups.append(gname)
                self.group_vars[gname] = g.get("vars", [])

    def find(self, thorn, name):
        t = self.alias.get(thorn.lower())
        if not t:
            return None
        return self.params.get(("%s::%s" % (t, name)).lower())


def parse_par(text):
    """Yield (lineno, thorn, name, value, raw) for every assignment, and the ActiveThorns value."""
    out = []
    i, n, line = 0, len(text), 1
    pat = re.compile(r"\s*([A-Za-z_][\w]*)\s*::\s*([A-Za-z_][\w\[\]]*)\s*=\s*", re.S)
    active = None
    while i < n:
        j = text.find("\n", i)
        if j < 0:
            j = n
        seg = text[i:j]
        s = seg.strip()
        if not s or s.startswith("#") or s.startswith("!"):
            i = j + 1
            line += 1
            continue
        m = re.match(r"\s*ActiveThorns\s*=\s*", seg, re.I)
        if m:
            val, k = _read_value(text, i + m.end())
            active = val
            line += text.count("\n", i, k)
            i = k
            continue
        m = pat.match(text, i)
        if not m or m.start() != i or "\n" in text[i:m.end()]:
            out.append((line, None, None, None, seg))
            i = j + 1
            line += 1
            continue
        val, k = _read_value(text, m.end())
        out.append((line, m.group(1), m.group(2), val, text[i:k].rstrip()))
        line += text.count("\n", i, k)
        i = k
    return out, active


def _read_value(text, i):
    n = len(text)
    while i < n and text[i] in " \t":
        i += 1
    if i < n and text[i] in "\"'":
        q = text[i]
        k = text.find(q, i + 1)
        if k < 0:
            k = n
        val = text[i + 1:k]
        k += 1
    else:
        k = i
        while k < n and text[k] not in "\n#!":
            k += 1
        val = text[i:k].strip()
    # skip the rest of the line (comment)
    e = text.find("\n", k)
    return val, (n if e < 0 else e + 1)


# ----------------------------------------------------------------------------
# GUI helpers
# ----------------------------------------------------------------------------

class Tooltip:
    def __init__(self, widget, text):
        self.widget, self.text, self.tip = widget, text, None
        widget.bind("<Enter>", self.show, add="+")
        widget.bind("<Leave>", self.hide, add="+")

    def show(self, _e=None):
        if self.tip or not self.text:
            return
        x = self.widget.winfo_rootx() + 20
        y = self.widget.winfo_rooty() + self.widget.winfo_height() + 2
        self.tip = tw = tk.Toplevel(self.widget)
        tw.wm_overrideredirect(True)
        tw.wm_geometry("+%d+%d" % (x, y))
        tk.Label(tw, text=self.text, justify="left", background="#ffffe0", relief="solid", borderwidth=1,
                 wraplength=520, font=("TkDefaultFont", 10)).pack(ipadx=4, ipady=2)

    def hide(self, _e=None):
        if self.tip:
            self.tip.destroy()
            self.tip = None


class ScrollFrame(ttk.Frame):
    def __init__(self, master, **kw):
        super().__init__(master, **kw)
        self.canvas = tk.Canvas(self, highlightthickness=0)
        self.vsb = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.win = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self.win, width=e.width))
        self.canvas.configure(yscrollcommand=self.vsb.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        self.vsb.pack(side="right", fill="y")
        self.inner.bind("<Enter>", lambda e: self._bind(True))
        self.inner.bind("<Leave>", lambda e: self._bind(False))

    def _bind(self, on):
        if on:
            self.canvas.bind_all("<MouseWheel>", self._wheel)
            self.canvas.bind_all("<Button-4>", lambda e: self.canvas.yview_scroll(-3, "units"))
            self.canvas.bind_all("<Button-5>", lambda e: self.canvas.yview_scroll(3, "units"))
        else:
            self.canvas.unbind_all("<MouseWheel>")
            self.canvas.unbind_all("<Button-4>")
            self.canvas.unbind_all("<Button-5>")

    def _wheel(self, e):
        d = e.delta
        if sys.platform == "darwin":
            self.canvas.yview_scroll(-d, "units")
        else:
            self.canvas.yview_scroll(-int(d / 120) * 3, "units")


# Tabs: (title, [thorns], intro)
TABS = [
    ("Grid & Time", ["CartGrid3D", "Carpet", "PeriodicCarpet", "Time", "Cactus"],
     "Computational domain, resolution, boundaries, time step and when the run stops."),
    ("Initial Data", ["MHD_INIT"], "Choice of space-time and matter initial data and their parameters."),
    ("Evolution", ["SpecGRMHD"], "GRMHD / BSSN evolution: derivatives, gauge, resistivity, dark matter, ..."),
    ("Time Integration", ["MoL"], "Method of Lines integrator and adaptive step size control."),
    ("Analysis", ["MHD_Analysis", "NaNChecker"], "Spectra, phase transitions, expansion and safety checks."),
    ("Output", ["IOUtil", "IOBasic", "CarpetIOScalar", "CarpetIOASCII", "CarpetIOHDF5", "IOSpectrum"],
     "Output directory, formats (HDF5, XDMF, ASCII, scalars, power spectra), frequency and checkpointing."),
]

IMPORTANT = {  # shown first, in this order
    "CartGrid3D": ["type", "xmin", "xmax", "ymin", "ymax", "zmin", "zmax"],
    "Carpet": ["global_nx", "global_ny", "global_nz", "ghost_size"],
    "Cactus": ["terminate", "cctk_itlast", "cctk_final_time", "max_runtime", "cctk_initial_time"],
    "Time": ["timestep_method", "timestep", "dtfac"],
    "IOUtil": ["out_dir", "checkpoint_dir", "checkpoint_every", "checkpoint_on_terminate", "recover",
               "recover_dir"],
    "CarpetIOHDF5": ["out_every", "out_vars", "out_when", "out_at", "out_dlog", "xdmf_time"],
    "IOSpectrum": ["out_every", "out_vars", "vectors"],
    "MHD_INIT": ["initial_data", "initial_gauge", "gauge_condition", "initial_mhd"],
    "SpecGRMHD": ["diff", "bound", "slicing"],
    "MoL": ["ODE_Method", "RK_stepsize", "maximum_relative_error"],
}

COMPAT_ONLY = {("Carpet", "max_refinement_levels"), ("Carpet", "refinement_factor"),
               ("Carpet", "enable_all_storage"), ("Carpet", "poison_new_timelevels"),
               ("Carpet", "adaptive_stepsize"), ("Carpet", "verbose"), ("CarpetLib", "poison_new_memory"),
               ("CarpetRegrid2", "regrid_every")}

# Not shown on the tabs (a value from a loaded .par file is still kept and written back): read by
# nothing in this build, set automatically, or MoL/driver internals no run needs. From the parameter
# audit of December 2026 (each choice tested on the shock-tube and Biermann 32^3 setups).
HIDDEN = {
    ("Cactus", "cctk_run_title"), ("Cactus", "presync_mode"), ("CartGrid3D", "domain"),
    ("MHD_INIT", "accelerate"), ("MHD_INIT", "Beta0"), ("MHD_INIT", "eps_cof0"), ("SpecGRMHD", "po"),
    ("MoL", "MoL_Memory_Always_On"), ("MoL", "MoL_Num_ArrayEvolved_Vars"), ("MoL", "MoL_Num_ArrayConstrained_Vars"),
    ("MoL", "MoL_Num_ArraySaveAndRestore_Vars"), ("MoL", "disable_prolongation"),
    # filled in by the thorns themselves
    ("MoL", "MoL_Num_Evolved_Vars"), ("MoL", "MoL_Num_Evolved_Vars_Slow"), ("MoL", "MoL_Num_Constrained_Vars"),
    ("MoL", "MoL_Num_SaveAndRestore_Vars"), ("MoL", "MoL_Max_Evolved_Array_Size"),
    ("SpecGRMHD", "MHD_MaxNumEvolvedVars"), ("SpecGRMHD", "MHD_MaxNumConstrainedVars"),
    ("SpecGRMHD", "MHD_MaxNumSandRVars"),
    # MoL internals and debugging
    ("MoL", "initial_data_is_crap"), ("MoL", "copy_ID_after_MoL_PostStep"), ("MoL", "skip_initial_copy"),
    ("MoL", "set_ID_boundaries"), ("MoL", "init_RHS_zero"), ("MoL", "run_MoL_PostStep_in_Post_Recover_Variables"),
    ("MoL", "MoL_Tiny"), ("MoL", "MoL_NaN_Check"), ("MoL", "verbose"), ("MoL", "print_adams_step"),
    # set from ODE_Method (see MOL_STEPS)
    ("MoL", "MoL_Intermediate_Steps"), ("MoL", "MoL_Num_Scratch_Levels"),
    # only for methods no longer offered (AB, Adams, Generic, ICN-avg), or a second step controller
    # that competes with RK_stepsize and aborts for methods without an error estimate
    ("MoL", "AB_Type"), ("MoL", "adams_stepsize"), ("MoL", "Generic_Type"), ("MoL", "Generic_Method_Descriptor"),
    ("MoL", "ICN_avg_theta"), ("MoL", "ICN_avg_swapped"), ("MoL", "adaptive_stepsize"),
    ("MoL", "maximum_absolute_error"), ("MoL", "RHS_error_weight"), ("MoL", "safety_factor"),
}

# Keyword choices offered; the others crash or do nothing in this build (a loaded .par file that uses
# one keeps it, with a warning).
CHOICES = {
    # z-slab aborts unless nz divides evenly by the process count (SpecDeriv needs FFTW's layout)
    ("Carpet", "decomposition"): ["fftw-slab"],
    # AB segfaults, Adams is unrecognised, Generic/Table aborts, the multirate methods have no slow
    # variables to treat; Euler/RK2/ICN are low order
    ("MoL", "ODE_Method"): ["RK45CK", "RK45", "RK65", "RK87", "RK4", "RK3"],
    # Spectral_1d segfaults; None leaves the derivatives unset (NaNs)
    ("SpecGRMHD", "diff"): ["Spectral", "Finite", "Finite4", "SCR3"],
    # radiation and robin are not supported by the standalone driver
    ("SpecGRMHD", "bound"): ["none", "flat", "static", "zero"],
    # box ignores xmin..zmax and makes the grid [-0.5, 0.5]
    ("CartGrid3D", "type"): ["byrange", "byspacing"],
    # none leaves the lapse unset (NaNs)
    ("MHD_INIT", "initial_gauge"): ["geodesic", "scale", "gowdy", "gwave"],
}

# MoL_Intermediate_Steps and MoL_Num_Scratch_Levels each method needs (MoL ParamCheck.c), and
# whether it has the error estimate RK_stepsize needs
MOL_STEPS = {"RK45CK": (6, 6, True), "RK45": (6, 6, True), "RK65": (8, 8, True), "RK87": (13, 13, True),
             "RK4": (4, 1, False), "RK3": (3, 0, False)}


class App(tk.Tk):
    def __init__(self, schema_path, par_path=None):
        super().__init__()
        self.title(APP)
        self.geometry("1180x820")
        self.minsize(900, 600)
        with open(schema_path) as f:
            self.model = Model(json.load(f))
        self.vars = {}           # key -> tk.StringVar
        self.widgets = {}        # key -> (row frame, label)
        self.explicit = set()    # keys explicitly present in the par file / edited
        self.extra_lines = []    # assignments for thorns the standalone build does not need, verbatim
        self.unknown_lines = []  # parameters this version does not have, kept verbatim (the simulator ignores them)
        self.par_path = None
        self.proc = None
        self.q = queue.Queue()
        self.exe = tk.StringVar(value=find_executable())
        self.nprocs = tk.StringVar(value=str(min(os.cpu_count() or 1, 4)))
        self.mpirun = tk.StringVar(value=find_mpiexec())
        self.workdir = tk.StringVar(value=os.getcwd())
        self.status = tk.StringVar(value="")
        self.tab_of = {}         # parameter key -> its tab (ScrollFrame)
        self.tab_title = {}      # parameter tab -> its plain title (a search adds match counts)
        self.compat_only = COMPAT_ONLY
        self.filter = tk.StringVar()
        self.scale = tk.StringVar(value=scales.PRESETS[0][0])
        self._build()
        self._load_defaults()
        if par_path:
            self.load_par(par_path)
        elif find_default_par():
            self.load_par(find_default_par(), as_template=True)
        self.after(100, self._poll)
        self.protocol("WM_DELETE_WINDOW", self.on_close)

    # ------------------------------------------------------------------ layout
    def _build(self):
        style = ttk.Style(self)
        if "clam" in style.theme_names() and sys.platform.startswith("linux"):
            style.theme_use("clam")
        style.configure("Changed.TLabel", foreground="#0b5cad")
        style.configure("Error.TLabel", foreground="#b00020")
        style.configure("Found.TLabel", background="#ffe066")
        style.configure("Head.TLabel", font=("TkDefaultFont", 12, "bold"))

        menubar = tk.Menu(self)
        fm = tk.Menu(menubar, tearoff=0)
        fm.add_command(label="New (defaults: Biermann 128³)", command=self.new_default)
        fm.add_command(label="New (blank code defaults)", command=self.new_blank)
        fm.add_command(label="Open parameter file…", command=self.open_par, accelerator="Ctrl+O")
        fm.add_command(label="Save parameter file", command=self.save_par, accelerator="Ctrl+S")
        fm.add_command(label="Save parameter file as…", command=self.save_par_as)
        fm.add_command(label="Revert to saved", command=self.revert_to_saved)
        fm.add_separator()
        fm.add_command(label="Export cluster job script…", command=self.export_job)
        fm.add_separator()
        fm.add_command(label="Quit", command=self.on_close)
        menubar.add_cascade(label="File", menu=fm)
        hm = tk.Menu(menubar, tearoff=0)
        hm.add_command(label="SpecCosmo guide", command=self.show_help, accelerator="F1")
        hm.add_command(label="Parameter reference", command=lambda: self.show_help(tab="params"))
        hm.add_command(label="Cactus concepts", command=lambda: self.show_help(tab="cactus"))
        hm.add_command(label="Remote runs: where files are kept", command=lambda: self.show_help(tab="remote"))
        hm.add_separator()
        hm.add_command(label="About", command=lambda: messagebox.showinfo(
            APP, "SpecCosmo — spectral GRMHD simulations of the early universe.\n\n"
                 "Hover over a parameter name to see its description and allowed values; "
                 "double-click it for the full entry in the guide. "
                 "Blue names differ from the code default; right-click a name to reset it."))
        menubar.add_cascade(label="Help", menu=hm)
        self.config(menu=menubar)
        self.bind_all("<F1>", lambda e: self.show_help())
        self.bind_all("<Control-o>", lambda e: self.open_par())
        self.bind_all("<Control-s>", lambda e: self.save_par())
        self.bind_all("<Command-o>", lambda e: self.open_par())
        self.bind_all("<Command-s>", lambda e: self.save_par())

        top = ttk.Frame(self, padding=(8, 6))
        top.pack(fill="x")
        ttk.Label(top, text="Search parameters:").pack(side="left")
        e = ttk.Entry(top, textvariable=self.filter, width=30)
        e.pack(side="left", padx=4)
        self.filter.trace_add("write", lambda *a: self._apply_filter())
        ttk.Button(top, text="Validate", command=self.validate_all).pack(side="left", padx=8)
        ttk.Button(top, text="Help", command=self.show_help).pack(side="left")
        ttk.Label(top, text="Physical scale:").pack(side="left", padx=(16, 2))
        sc = ttk.Combobox(top, textvariable=self.scale, state="readonly", width=34,
                          values=[lab for lab, _ in scales.PRESETS] + [scales.CUSTOM])
        sc.pack(side="left")
        sc.bind("<<ComboboxSelected>>", lambda e: self.choose_scale())
        Tooltip(sc, "Sets the box size and rescales the initial perturbations from the CMB calibration "
                    "(dT/T = 4.0e-5 at recombination, Planck 2018 background):\n"
                    "  scalar amplitudes follow the Planck tilt, k^((n_s-1)/2), n_s = %.4f;\n"
                    "  ts_ratio keeps the tensors flat; EW/QCD velocities and the background are the same "
                    "at every scale;\n  a seed field maxbb follows the causal spectrum P_B ~ k^2 (x R^2.5).\n"
                    "Every parameter can still be edited afterwards on the tabs."
                    % scales.N_S)
        self.file_label = ttk.Label(top, text="(unsaved)")
        self.file_label.pack(side="right")

        self.nb = ttk.Notebook(self)
        self.nb.pack(fill="both", expand=True, padx=6, pady=4)
        self._build_run_tab()
        for title, thorns, intro in TABS:
            self._build_param_tab(title, thorns, intro)
        other = [t["thorn"] for t in self.model.thorns
                 if self.model.by_thorn.get(t["thorn"]) and not any(t["thorn"] in ts for _, ts, _ in TABS)]
        if other:
            self._build_param_tab("Other", other, "Compatibility parameters (accepted for Cactus parameter files).")
        self._build_results_tab()
        ttk.Label(self, textvariable=self.status, anchor="w", padding=(8, 2)).pack(fill="x")

    def _build_param_tab(self, title, thorns, intro):
        sf = ScrollFrame(self.nb)
        self.nb.add(sf, text=title)
        self.tab_title[sf] = title
        for t in thorns:
            for p in self.model.by_thorn.get(t, []):
                self.tab_of[p.key] = sf
        f = sf.inner
        ttk.Label(f, text=intro, padding=(6, 6)).grid(row=0, column=0, columnspan=3, sticky="w")
        r = 1
        for t in thorns:
            ps = self.model.by_thorn.get(t, [])
            if not ps:
                continue
            ttk.Label(f, text=t, style="Head.TLabel", padding=(6, 10, 6, 2)).grid(row=r, column=0, columnspan=3,
                                                                                 sticky="w")
            r += 1
            order = IMPORTANT.get(t, [])
            ps = sorted(ps, key=lambda p: (order.index(p.name) if p.name in order else len(order), p.name.lower()))
            for p in ps:
                if (p.thorn, p.name) in HIDDEN:
                    self._hidden_param(p)
                else:
                    r = self._param_row(f, r, p)
        f.columnconfigure(1, weight=1)

    def _param_menu(self, event, p):
        m = tk.Menu(self, tearoff=0)
        default = p.normalize(p.default)
        m.add_command(label="Reset to default (%s)" % (default if len(default) < 40 else default[:37] + "…"),
                      command=lambda: self.reset_param(p),
                      state="normal" if self.vars[p.key].get() != default else "disabled")
        m.add_command(label="Help for %s" % p.name, command=lambda: self.show_help(param_key=p.key))
        try:
            m.tk_popup(event.x_root, event.y_root)
        finally:
            m.grab_release()

    def reset_param(self, p):
        self.vars[p.key].set(p.normalize(p.default))
        self.explicit.discard(p.key)  # no longer written to the .par file
        self._style_label(p)
        self.status.set("%s reset to its default, %s" % (p.key, p.normalize(p.default)))

    def revert_to_saved(self):
        if not self.par_path or not os.path.exists(self.par_path):
            messagebox.showinfo(APP, "This parameter set has not been saved to a file yet.")
            return
        if messagebox.askyesno(APP, "Discard all changes since %s was last saved?" % os.path.basename(self.par_path)):
            self.load_par(self.par_path)
            self.status.set("Reverted to %s" % self.par_path)

    def _hidden_param(self, p):
        """A parameter kept off the tabs: its value is still loaded, written and auto-set."""
        var = tk.StringVar(value=p.normalize(p.default))
        self.vars[p.key] = var
        var.trace_add("write", lambda *a, p=p: self.explicit.add(p.key))

    def _param_row(self, f, r, p):
        var = tk.StringVar(value=p.normalize(p.default))
        self.vars[p.key] = var
        label = ttk.Label(f, text=p.name, padding=(18, 1, 6, 1))
        label.grid(row=r, column=0, sticky="w")
        tip = p.desc
        if p.ranges:
            tip += "\n\nAllowed:\n" + "\n".join("  %s%s" % (x["range"], (" — " + x["desc"]) if x.get("desc") else "")
                                             for x in p.ranges[:25])
        tip += "\n\nDefault: %s\n(double-click the name for more)" % p.default
        if (p.thorn, p.name) in COMPAT_ONLY:
            tip += "\n(accepted for compatibility; no effect in this standalone build)"
        Tooltip(label, tip)
        label.bind("<Double-Button-1>", lambda e, p=p: self.show_help(param_key=p.key))
        for ev in ("<Button-3>", "<Button-2>", "<Control-Button-1>"):  # right-click on every platform
            label.bind(ev, lambda e, p=p: self._param_menu(e, p))
        if p.type == "BOOLEAN":
            w = ttk.Checkbutton(f, variable=var, onvalue="yes", offvalue="no")
        elif p.type == "KEYWORD":
            w = ttk.Combobox(f, textvariable=var, values=CHOICES.get((p.thorn, p.name), p.keywords()),
                             state="readonly", width=34)
        else:
            w = ttk.Entry(f, textvariable=var, width=44 if p.type == "STRING" else 24)
        w.grid(row=r, column=1, sticky="w", padx=4, pady=1)
        extra = ttk.Frame(f)
        extra.grid(row=r, column=2, sticky="w")
        if p.type == "STRING" and (p.name.lower().endswith("_vars") or p.name.lower() == "check_vars"):
            ttk.Button(extra, text="Choose…", command=lambda p=p: self.pick_vars(p)).pack(side="left")
        if p.type == "STRING" and p.name.lower().endswith("_dir"):
            ttk.Button(extra, text="Browse…", command=lambda p=p: self.pick_dir(p)).pack(side="left")
        short = p.desc if len(p.desc) < 70 else p.desc[:67] + "…"
        ttk.Label(extra, text=short, foreground="#666").pack(side="left", padx=6)
        self.widgets[p.key] = (label, w, extra, r, f)
        var.trace_add("write", lambda *a, p=p: self._changed(p))
        return r + 1

    def show_help(self, param_key=None, tab=None):
        speccosmo_help.HelpWindow.show(self, param_key=param_key, tab=tab)

    def goto_param(self, key):
        """Bring the form to a parameter (from the guide)."""
        sf, wd = self.tab_of.get(key), self.widgets.get(key)
        if not sf or not wd:
            return
        self.filter.set("")
        self.nb.select(sf)
        self.lift()
        label, w = wd[0], wd[1]
        self.update_idletasks()
        h = max(sf.inner.winfo_height(), 1)
        sf.canvas.yview_moveto(max(0.0, (label.winfo_y() - 60) / h))
        w.focus_set()
        label.configure(style="Found.TLabel")
        self.after(1500, lambda: self._style_label(self.model.params[key.lower()]))

    def _changed(self, p):
        self.explicit.add(p.key)
        self._style_label(p)
        if (p.thorn, p.name) == ("MoL", "ODE_Method"):
            self._mol_method_changed()

    def _mol_method_changed(self):
        """Keep MoL's step and scratch counts right for the method; RK_stepsize needs an error estimate."""
        m = self.model.find("MoL", "ODE_Method")
        steps = MOL_STEPS.get(self.vars[m.key].get())
        if not steps:
            return
        for name, val in (("MoL_Intermediate_Steps", steps[0]), ("MoL_Num_Scratch_Levels", steps[1])):
            q = self.model.find("MoL", name)
            if q and self.vars[q.key].get() != str(val):
                self.vars[q.key].set(str(val))
        q = self.model.find("MoL", "RK_stepsize")
        if q and not steps[2] and self.vars[q.key].get() == "yes":
            self.vars[q.key].set("no")
            self.status.set("%s has no error estimate: adaptive RK steps (RK_stepsize) switched off"
                            % self.vars[m.key].get())

    def _style_label(self, p):
        if p.key not in self.widgets:
            return
        label = self.widgets[p.key][0]
        v = self.vars[p.key].get()
        if p.check(v):
            label.configure(style="Error.TLabel")
        elif p.normalize(v) != p.normalize(p.default):
            label.configure(style="Changed.TLabel")
        else:
            label.configure(style="TLabel")

    def _apply_filter(self):
        q = self.filter.get().strip().lower()
        hits = dict.fromkeys(self.tab_title, 0)
        for key, (label, w, extra, r, f) in self.widgets.items():
            p = self.model.params[key.lower()]
            show = not q or q in key.lower() or q in p.desc.lower()
            if show and self.tab_of.get(key) in hits:
                hits[self.tab_of[key]] += 1
            for x in (label, w, extra):
                if show:
                    x.grid()
                else:
                    x.grid_remove()
        # each tab's label shows its number of matches while a search is active
        for tab, title in self.tab_title.items():
            self.nb.tab(tab, text="%s (%d)" % (title, hits[tab]) if q else title)
        if not q:
            if self.status.get().startswith('Search "'):
                self.status.set("")
            return
        total = sum(hits.values())
        self.status.set('Search "%s": %d parameter%s' % (q, total, "" if total == 1 else "s") if total
                        else 'Search "%s": no parameter matches' % q)
        # go to the first tab with a match, unless the one in view already has some
        try:
            current = self.nametowidget(self.nb.select())
        except (KeyError, tk.TclError):
            current = None
        if total and not hits.get(current):
            for tab_id in self.nb.tabs():
                tab = self.nametowidget(tab_id)
                if hits.get(tab):
                    self.nb.select(tab)
                    break

    # --------------------------------------------------------------- Run tab
    def _build_run_tab(self):
        f = ttk.Frame(self.nb, padding=8)
        self.nb.add(f, text="Run")
        g = ttk.LabelFrame(f, text="Run on this computer", padding=8)
        g.pack(fill="x")
        rows = [("SpecCosmo executable", self.exe, "file"), ("MPI launcher", self.mpirun, "file"),
                ("Working directory", self.workdir, "dir")]
        for i, (lab, var, kind) in enumerate(rows):
            ttk.Label(g, text=lab).grid(row=i, column=0, sticky="w")
            ttk.Entry(g, textvariable=var, width=70).grid(row=i, column=1, sticky="we", padx=4, pady=2)
            ttk.Button(g, text="Browse…", command=lambda v=var, k=kind: self._browse(v, k)).grid(row=i, column=2)
        ttk.Label(g, text="MPI processes").grid(row=3, column=0, sticky="w")
        ttk.Spinbox(g, from_=1, to=4096, textvariable=self.nprocs, width=8).grid(row=3, column=1, sticky="w", padx=4)
        g.columnconfigure(1, weight=1)
        ttk.Label(g, foreground="#666", wraplength=900, justify="left",
                  text="The number of processes must not exceed the number of interior grid points in z "
                       "(global_nz − 2·ghost_size); for spectral runs it should divide it evenly.").grid(
            row=4, column=0, columnspan=3, sticky="w", pady=(4, 0))

        b = ttk.Frame(f, padding=(0, 8))
        b.pack(fill="x")
        if speccosmo_remote_gui is not None:
            speccosmo_remote_gui.RemotePanel(f, self).pack(fill="x", before=b)
            ttk.Frame(f, height=6).pack(fill="x", before=b)
        self.run_btn = ttk.Button(b, text="▶ Start simulation", command=self.run)
        self.run_btn.pack(side="left")
        self.stop_btn = ttk.Button(b, text="■ Stop (checkpoint and finish)", command=self.stop, state="disabled")
        self.stop_btn.pack(side="left", padx=6)
        self.kill_btn = ttk.Button(b, text="Kill", command=self.kill, state="disabled")
        self.kill_btn.pack(side="left")
        ttk.Button(b, text="Check parameters", command=self.check_only).pack(side="left", padx=12)
        ttk.Button(b, text="Export cluster job script…", command=self.export_job).pack(side="left")
        ttk.Button(b, text="Open output folder", command=self.open_output).pack(side="right")

        lf = ttk.LabelFrame(f, text="Simulation output", padding=4)
        lf.pack(fill="both", expand=True)
        self.log = tk.Text(lf, wrap="none", font=("Menlo" if sys.platform == "darwin" else "Monospace", 10),
                           height=20, background="#111", foreground="#e8e8e8", insertbackground="white")
        ys = ttk.Scrollbar(lf, orient="vertical", command=self.log.yview)
        xs = ttk.Scrollbar(lf, orient="horizontal", command=self.log.xview)
        self.log.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        self.log.grid(row=0, column=0, sticky="nsew")
        ys.grid(row=0, column=1, sticky="ns")
        xs.grid(row=1, column=0, sticky="ew")
        lf.rowconfigure(0, weight=1)
        lf.columnconfigure(0, weight=1)
        self.log.tag_configure("err", foreground="#ff8080")
        self.log.tag_configure("info", foreground="#80c0ff")

    def _browse(self, var, kind):
        if kind == "dir":
            d = filedialog.askdirectory(initialdir=var.get() or os.getcwd())
        else:
            d = filedialog.askopenfilename(initialdir=os.path.dirname(var.get()) or os.getcwd())
        if d:
            var.set(d)

    # ----------------------------------------------------------- Results tab
    LOCAL_SOURCE = "This computer (the run folder above)"
    X_AXES = {"time": None, "scale factor": "scale_output.average.asc", "age": "univ_age.average.asc"}

    def _build_results_tab(self):
        f = ttk.Frame(self.nb, padding=8)
        self.results_tab = f
        self.nb.add(f, text="Results")
        top = ttk.Frame(f)
        top.pack(fill="x")
        ttk.Label(top, text="Source:").pack(side="left")
        self.res_source = tk.StringVar(value=self.LOCAL_SOURCE)
        self.res_sources = {self.LOCAL_SOURCE: None}
        self.res_combo = ttk.Combobox(top, textvariable=self.res_source, state="readonly", width=52,
                                      values=[self.LOCAL_SOURCE])
        self.res_combo.pack(side="left", padx=(4, 8))
        self.res_combo.bind("<<ComboboxSelected>>", lambda e: self.refresh_results())
        self.res_combo.bind("<Button-1>", lambda e: self._reload_sources(), add="+")
        Tooltip(self.res_combo, "Plot the output of a local run, or of a remote job without downloading it: "
                                "the remote computer reads the files and sends back only what is plotted "
                                "(scalar series thinned to 2000 points, the last 1D output, up to 8 spectra).")
        ttk.Button(top, text="Refresh", command=self.refresh_results).pack(side="left")
        ttk.Button(top, text="Summary", command=self.show_summary).pack(side="left", padx=(6, 0))
        ttk.Label(top, text="X axis:").pack(side="left", padx=(12, 2))
        self.res_xaxis = tk.StringVar(value="scale factor")
        xa = ttk.Combobox(top, textvariable=self.res_xaxis, state="readonly", width=12,
                          values=list(self.X_AXES))
        xa.pack(side="left")
        xa.bind("<<ComboboxSelected>>", lambda e: self.plot_selected())
        Tooltip(xa, "Horizontal axis of scalar plots. Scale factor and age come from scale_output and "
                    "univ_age, matched by iteration. Axes switch to logarithmic when the data span more "
                    "than three decades.")
        ttk.Label(top, text="Filter:").pack(side="left", padx=(12, 2))
        self.res_filter = tk.StringVar()
        fe = ttk.Entry(top, textvariable=self.res_filter, width=18)
        fe.pack(side="left")
        self.res_filter.trace_add("write", lambda *a: self._fill_results())
        ttk.Label(f, text="Scalar, 1D and spectrum output files. HDF5 files (*.h5) open directly in ParaView/VisIt "
                          "via the *.xmf files, or in Python with h5py.", foreground="#666").pack(fill="x", pady=(4, 0))
        pw = ttk.PanedWindow(f, orient="horizontal")
        pw.pack(fill="both", expand=True, pady=6)
        lb_frame = ttk.Frame(pw)
        self.files = tk.Listbox(lb_frame, width=40, exportselection=False)
        sb = ttk.Scrollbar(lb_frame, orient="vertical", command=self.files.yview)
        self.files.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.files.pack(fill="both", expand=True)
        self.files.bind("<<ListboxSelect>>", lambda e: self.plot_selected())
        pw.add(lb_frame, weight=1)
        self.plot_frame = ttk.Frame(pw)
        pw.add(self.plot_frame, weight=4)
        self.res_names = []
        self._plot_token = 0
        self.fig = None
        try:
            import matplotlib
            matplotlib.use("TkAgg")
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
            from matplotlib.figure import Figure
            self.fig = Figure(figsize=(6, 4), dpi=100)
            self.ax = self.fig.add_subplot(111)
            self.canvas = FigureCanvasTkAgg(self.fig, master=self.plot_frame)
            NavigationToolbar2Tk(self.canvas, self.plot_frame)
            self.canvas.get_tk_widget().pack(fill="both", expand=True)
        except Exception:
            ttk.Label(self.plot_frame, text="Install matplotlib to plot results here.").pack(pady=20)

    def _reload_sources(self):
        """Offer every remote job in ~/.speccosmo/jobs.json, newest first."""
        if speccosmo_remote_gui is None:
            return
        R = speccosmo_remote_gui.R
        self.res_sources = {self.LOCAL_SOURCE: None}
        for j in reversed(R.jobs()):
            label = "%s  [%s, %s]" % (j["id"], j.get("host", "?"), (j.get("state") or "?").lower())
            self.res_sources[label] = j["id"]
        self.res_combo["values"] = list(self.res_sources)
        if self.res_source.get() not in self.res_sources:  # keep the selected job across state changes
            cur = self._remote_job()
            match = [k for k, v in self.res_sources.items() if cur and v == cur]
            self.res_source.set(match[0] if match else self.LOCAL_SOURCE)

    def _remote_job(self):
        label = self.res_source.get()
        if label in self.res_sources:
            return self.res_sources[label]
        return label.split()[0] if label != self.LOCAL_SOURCE else None

    def analyze_job(self, job_id):
        """Show a remote job's output on the Results tab (from the Remote jobs window)."""
        self._reload_sources()
        for label, jid in self.res_sources.items():
            if jid == job_id:
                self.res_source.set(label)
        self.nb.select(self.results_tab)
        self.refresh_results()
        self.show_summary()

    def output_dir(self):
        d = self.vars["IOUtil::out_dir"].get()
        if "$parfile" in d:
            stem = os.path.splitext(os.path.basename(self.par_path or "run.par"))[0]
            d = d.replace("$parfile", stem)
        return d if os.path.isabs(d) else os.path.join(self.workdir.get(), d)

    def _fill_results(self):
        pat = self.res_filter.get().strip().lower()
        self.files.delete(0, "end")
        for n in self.res_names:
            if pat in n.lower():
                self.files.insert("end", n)

    def refresh_results(self):
        jid = self._remote_job()
        self.res_names = []
        self._fill_results()
        if jid:
            self.status.set("Listing the output of %s on the remote computer…" % jid)
            R = speccosmo_remote_gui.R

            def done(r, jid=jid):
                if self._remote_job() != jid:
                    return
                self.res_names = [n for n, _size in r["files"]]
                self._fill_results()
                if not r["exists"]:
                    self.status.set("%s: no output folder yet (%s)" % (jid, r["outdir"]))
                else:
                    self.status.set("%s: %d ASCII output files, %d HDF5 files in %s (on the remote computer)"
                                    % (jid, len(r["files"]), r["hdf5_files"], r["outdir"]))
            speccosmo_remote_gui.run_bg(self, lambda: R.analyze_list(jid), done,
                                        lambda e: self.status.set("Cannot list %s: %s" % (jid, e)))
            return
        d = self.output_dir()
        if not os.path.isdir(d):
            self.status.set("Output directory %s does not exist yet." % d)
            return
        names = sorted(n for n in os.listdir(d) if n.endswith(".asc"))
        sd = os.path.join(d, "spectra")
        if os.path.isdir(sd):
            names += sorted("spectra/" + n for n in os.listdir(sd) if n.endswith(".spectrum.asc"))
        self.res_names = names
        self._fill_results()
        self.status.set("%d ASCII output files in %s" % (len(names), d))

    def show_summary(self):
        """Latest cosmology scalars, scale-factor printouts and NaN warnings, in a window."""
        jid = self._remote_job()
        if jid:
            R = speccosmo_remote_gui.R
            self.status.set("Summarizing %s on the remote computer…" % jid)
            speccosmo_remote_gui.run_bg(self, lambda: R.format_summary(R.analyze_summary(jid), jid),
                                        lambda text: (self._summary_window(jid, text), self.status.set("")),
                                        lambda e: self.status.set("Cannot summarize %s: %s" % (jid, e)))
            return
        import speccosmo_analyze
        d = self.output_dir()
        if not os.path.isdir(d):
            self.status.set("Output directory %s does not exist yet." % d)
            return
        self._summary_window("local run", speccosmo_analyze.format_summary(
            speccosmo_analyze.summary(self.workdir.get(), d), d))

    def _summary_window(self, title, text):
        w = tk.Toplevel(self)
        w.title("Summary: %s" % title)
        w.geometry("760x520")
        t = tk.Text(w, wrap="none", font=("Menlo" if sys.platform == "darwin" else "Monospace", 11))
        t.pack(fill="both", expand=True, padx=8, pady=8)
        t.insert("end", text)
        t.configure(state="disabled")

    def plot_spectrum(self, lines, name):
        """Power spectra: power per k against k, one curve per output time (at most 8 shown)."""
        blocks, head = [], None
        for line in lines:
            if line.startswith("# iteration"):
                w = line.split()
                head = {"it": int(w[2]), "time": float(w[4]), "a": float(w[6]), "age": float(w[8])}
                blocks.append((head, []))
            elif blocks and line.strip() and not line.startswith("#"):
                blocks[-1][1].append([float(x) for x in line.split()])
        gw = name.endswith("gw_strain.spectrum.asc")  # 10 columns: k f f_today modes ... h_c ... trusted
        blocks = [b for b in blocks if b[1] and any(r[6] > 0 for r in b[1])]
        if not blocks:
            self.status.set("%s: no nonzero spectrum yet" % name)
            return
        if len(blocks) > 8:
            step = (len(blocks) - 1) / 7.0
            blocks = [blocks[int(round(i * step))] for i in range(8)]
        import math
        for i, (h, rows) in enumerate(blocks):
            if gw:  # characteristic strain against today's frequency, trusted shells only
                k = [r[2] for r in rows if r[6] > 0 and r[9] > 0]
                p = [r[6] for r in rows if r[6] > 0 and r[9] > 0]
            else:
                k = [r[3] for r in rows if r[6] > 0 and r[10] > 0]
                p = [r[6] for r in rows if r[6] > 0 and r[10] > 0]
            if math.isfinite(h["a"]):
                label = "a = %.4g (it %d)" % (h["a"], h["it"])
            else:
                label = "t = %.4g (it %d)" % (h["time"], h["it"])
            self.ax.loglog(k, p, ".-", label=label, color=self._cmap(i / max(1, len(blocks) - 1)))
        if gw:
            self.ax.set_xlabel("frequency today (Hz)")
            self.ax.set_ylabel("characteristic strain h_c")
            self.ax.set_title("gravitational-wave strain (trusted shells)")
        else:
            self.ax.set_xlabel("k (1 / grid length unit)")
            self.ax.set_ylabel("power per k")
            self.ax.set_title(name.split("/")[-1].replace(".spectrum.asc", "") + " (shells inside the Nyquist limit)")
        self.ax.legend(fontsize=8)

    def _cmap(self, x):
        import matplotlib
        return matplotlib.colormaps["viridis"](0.1 + 0.8 * x)

    def plot_selected(self):
        if not self.fig or not self.files.curselection():
            return
        name = self.files.get(self.files.curselection()[0])
        jid = self._remote_job()
        self._plot_token += 1
        token = self._plot_token
        if jid:
            R = speccosmo_remote_gui.R
            self.status.set("Reading %s of %s on the remote computer…" % (name, jid))

            xfile = self.X_AXES.get(self.res_xaxis.get())

            def work(name=name, jid=jid, xfile=xfile):
                text = R.analyze_get(jid, name)
                xtext = None
                if xfile and xfile != name and "\n# 1:iteration 2:time 3:data" in "\n" + text:
                    try:
                        xtext = R.analyze_get(jid, xfile)
                    except R.RemoteError:
                        pass
                return text, xtext

            def done(res, name=name, jid=jid):
                if token == self._plot_token:  # ignore answers for an earlier click
                    self.plot_lines(res[0].splitlines(), name, "%s (remote, reduced)" % jid,
                                    res[1].splitlines() if res[1] else None)
            speccosmo_remote_gui.run_bg(self, work, done,
                                        lambda e: self.status.set("Cannot read %s: %s" % (name, e)))
            return
        try:
            with open(os.path.join(self.output_dir(), name), errors="replace") as fh:
                lines = fh.read().splitlines()
        except OSError as e:
            self.status.set("Cannot read %s: %s" % (name, e))
            return
        xlines = None
        xfile = self.X_AXES.get(self.res_xaxis.get())
        if xfile and xfile != name:
            try:
                with open(os.path.join(self.output_dir(), xfile), errors="replace") as fh:
                    xlines = fh.read().splitlines()
            except OSError:
                pass
        self.plot_lines(lines, name, xlines=xlines)

    @staticmethod
    def _scalar_rows(lines):
        out = []
        for line in lines or ():
            if line.strip() and not line.startswith("#"):
                c = line.split()
                if len(c) == 3:
                    out.append((int(float(c[0])), float(c[1]), float(c[2])))
        return out

    def _autolog(self, values, axis):
        import math
        pos = [v for v in values if v > 0 and math.isfinite(v)]
        if len(pos) > 1 and not any(v < 0 for v in values) and max(pos) / min(pos) > 1e3:  # zeros are skipped
            (self.ax.set_xscale if axis == "x" else self.ax.set_yscale)("log")

    def plot_lines(self, lines, name, source="", xlines=None):
        self.ax.clear()
        try:
            if name.endswith(".spectrum.asc"):
                self.plot_spectrum(lines, name)
            else:
                rows, last_block = [], []
                for line in lines:
                    if line.startswith("# iteration"):
                        last_block = []
                    if not line.strip() or line.startswith("#"):
                        continue
                    cols = line.split()
                    rows.append(cols)
                    last_block.append(cols)
                if not rows:
                    self.status.set("%s: no data yet" % name)
                    self.canvas.draw()
                    return
                if len(rows[0]) == 3:  # scalar: it time value
                    data = self._scalar_rows(lines)
                    xlabel = "time"
                    xmap = {it: x for it, _t, x in self._scalar_rows(xlines)} if xlines else None
                    if xmap:
                        data = [(it, xmap[it], v) for it, _t, v in data if it in xmap]
                        xlabel = self.res_xaxis.get() + (" (s)" if self.res_xaxis.get() == "age" else "")
                    t = [r[1] for r in data]
                    v = [r[2] for r in data]
                    self.ax.plot(t, v, "-")
                    self._autolog(t, "x")
                    self._autolog(v, "y")
                    self.ax.set_xlabel(xlabel)
                    self.ax.set_title("%d points" % len(data) + (" — " + source if source else ""), fontsize=9)
                else:  # 1D: plot the last time block against the varying coordinate
                    ax_idx = {"x": 9, "y": 10, "z": 11, "d": 11}.get(name.rsplit(".", 2)[-2], 11)
                    xs = [float(r[ax_idx]) for r in last_block]
                    ys = [float(r[12]) for r in last_block]
                    self.ax.plot(xs, ys, ".-")
                    self.ax.set_xlabel("xyzd"[[9, 10, 11, 11].index(ax_idx)] if ax_idx != 11 else name.rsplit(".", 2)[-2])
                    self.ax.set_title("last output: iteration %s" % last_block[0][0]
                                      + (" — " + source if source else ""), fontsize=9)
                self.ax.set_ylabel(name.split(".")[0])
            self.fig.tight_layout()
            self.canvas.draw()
            if source:
                self.status.set("%s: %s" % (name, source))
        except Exception as e:
            self.status.set("Cannot plot %s: %s" % (name, e))

    # ------------------------------------------------------- physical scale
    def _half_width(self):
        p = self.model.find("CartGrid3D", "xmax")
        try:
            return float(self.vars[p.key].get()) if p else None
        except ValueError:
            return None

    def _sync_scale(self):
        """Show the preset matching the current box, or Custom."""
        lab = scales.preset_for(self._half_width())
        self.scale.set(lab or scales.CUSTOM)

    def choose_scale(self):
        lab = self.scale.get()
        if lab == scales.CUSTOM:
            hw = ScaleDialog(self, self._half_width() or scales.REF_HALF_WIDTH).result
            if hw is None:
                self._sync_scale()
                return
        else:
            hw = dict(scales.PRESETS)[lab]
        self.apply_scale(hw)

    def apply_scale(self, half_width):
        changed = []
        # carry the seed field from the current box (causal scaling); a box that cannot be read
        # (or a field of 0) leaves maxbb as it is
        b = self.model.find("MHD_INIT", "maxbb")
        try:
            maxbb = float(self.vars[b.key].get().replace("d", "e").replace("D", "e")) if b else 0.0
        except ValueError:
            maxbb = 0.0
        old = self._half_width()
        kw = {"maxbb": maxbb, "maxbb_half_width": abs(old)} if maxbb and old else {}
        for thorn, name, val in scales.parameters(half_width, **kw):
            p = self.model.find(thorn, name)
            if p is None:
                continue
            self.vars[p.key].set(p.normalize(val))
            self.explicit.add(p.key)
            changed.append("%s = %s" % (name, val))
        self._sync_scale()
        self.status.set("Scale: %s. Set %s" % (scales.describe(half_width), ", ".join(changed[6:])))

    # ----------------------------------------------------------- parameters
    def _load_defaults(self):
        for key, var in self.vars.items():
            p = self.model.params[key.lower()]
            var.set(p.normalize(p.default))
        self.explicit = set()
        self.extra_lines = []
        self.unknown_lines = []
        for key in self.vars:
            self._style_label(self.model.params[key.lower()])

    def new_default(self):
        d = find_default_par()
        if d:
            self.load_par(d, as_template=True)
        else:
            self.new_blank()

    def new_blank(self):
        self._load_defaults()
        p = self.model.find("CartGrid3D", "type")
        if p:
            self.vars[p.key].set("byrange")  # the code default, box, ignores xmin..zmax
        self.par_path = None
        self.file_label.configure(text="(unsaved)")
        self._sync_scale()

    def open_par(self):
        fn = filedialog.askopenfilename(filetypes=[("Parameter files", "*.par"), ("All files", "*")])
        if fn:
            self.load_par(fn)

    def load_par(self, fn, as_template=False):
        with open(fn, errors="replace") as fh:
            text = fh.read()
        self._load_defaults()
        entries, _active = parse_par(text)
        problems = []
        for line, thorn, name, val, raw in entries:
            if thorn is None:
                problems.append("line %d: cannot parse: %s" % (line, raw.strip()))
                continue
            p = self.model.find(thorn, name)
            if p is None:
                if thorn.lower() in IGNORED_THORNS:
                    self.extra_lines.append(raw)
                else:
                    self.unknown_lines.append(raw)
                    problems.append("line %d: %s::%s is not a parameter of this version (kept as written; the "
                                    "simulator ignores it)" % (line, thorn, name))
                continue
            self.vars[p.key].set(p.normalize(val))
            self.explicit.add(p.key)
            err = p.check(val)
            if err:
                problems.append("line %d: %s = %s: %s" % (line, p.key, val, err))
            offered = CHOICES.get((p.thorn, p.name))
            if offered and not err and p.normalize(val).lower() not in [c.lower() for c in offered]:
                problems.append("line %d: %s = %s crashes or is not supported in this build (kept; "
                                "the app offers %s)" % (line, p.key, val, ", ".join(offered)))
        if as_template:
            self.par_path = None
            self.file_label.configure(text="new run (defaults from %s)" % os.path.basename(fn))
        else:
            self.par_path = fn
            self.workdir.set(os.path.dirname(os.path.abspath(fn)))
            self.file_label.configure(text=fn)
        self.status.set("Loaded %s" % fn)
        self._sync_scale()
        if problems and not as_template:
            messagebox.showwarning(APP, "Some lines of %s need attention:\n\n%s" % (
                os.path.basename(fn), "\n".join(problems[:30])))

    def par_text(self):
        lines = ["# SpecCosmo parameter file written by the SpecCosmo GUI on %s" % time.strftime("%Y-%m-%d %H:%M"),
                 "# Only values that differ from the code defaults are listed.",
                 "",
                 'ActiveThorns = "%s"' % ACTIVE_THORNS, ""]
        written = set()
        for title, thorns, _ in TABS + [("Other", [t["thorn"] for t in self.model.thorns], "")]:
            block = []
            for t in thorns:
                for p in self.model.by_thorn.get(t, []):
                    if p.key in written:
                        continue
                    written.add(p.key)
                    v = p.normalize(self.vars[p.key].get())
                    if v == p.normalize(p.default) and p.key not in self.explicit:
                        continue
                    if v == p.normalize(p.default) and (p.thorn, p.name) in COMPAT_ONLY:
                        continue
                    block.append("%-45s = %s" % (p.key, p.format(v)))
            if block:
                lines.append("# --- %s ---" % title)
                lines += block
                lines.append("")
        if self.extra_lines:
            lines.append("# --- accepted for Cactus compatibility (no effect) ---")
            lines += self.extra_lines
            lines.append("")
        if self.unknown_lines:
            lines.append("# --- not parameters of this version: kept as written, ignored by the simulator ---")
            lines += self.unknown_lines
            lines.append("")
        return "\n".join(lines)

    def validate_all(self, quiet=False):
        errs = []
        for key, var in self.vars.items():
            p = self.model.params[key.lower()]
            e = p.check(var.get())
            if e:
                errs.append("%s = %s: %s" % (key, var.get(), e))
        # consistency checks
        try:
            nz = int(self.vars["Carpet::global_nz"].get())
            ng = int(self.vars["Carpet::ghost_size"].get())
            np_ = int(self.nprocs.get())
            if np_ > nz - 2 * ng:
                errs.append("%d MPI processes but only %d interior points in z" % (np_, nz - 2 * ng))
        except ValueError:
            pass
        if errs:
            messagebox.showerror(APP, "Please correct these parameters:\n\n" + "\n".join(errs[:40]))
            return False
        if not quiet:
            self.status.set("All parameters are valid.")
        return True

    def save_par(self):
        if not self.par_path:
            return self.save_par_as()
        if not self.validate_all(quiet=True):
            return False
        with open(self.par_path, "w") as fh:
            fh.write(self.par_text())
        self.status.set("Saved %s" % self.par_path)
        return True

    def save_par_as(self):
        fn = filedialog.asksaveasfilename(defaultextension=".par", initialdir=self.workdir.get(),
                                          filetypes=[("Parameter files", "*.par")])
        if not fn:
            return False
        self.par_path = fn
        self.file_label.configure(text=fn)
        self.workdir.set(os.path.dirname(os.path.abspath(fn)))
        return self.save_par()

    def pick_vars(self, p):
        win = tk.Toplevel(self)
        win.title("Choose variables for %s" % p.key)
        win.geometry("520x560")
        ttk.Label(win, text="Select groups (all variables of a group) to output:", padding=6).pack(anchor="w")
        lb = tk.Listbox(win, selectmode="multiple", exportselection=False)
        lb.pack(fill="both", expand=True, padx=6)
        current = set(x.lower() for x in self.vars[p.key].get().split())
        items = []
        for g in sorted(self.model.groups, key=str.lower):
            vs = self.model.group_vars.get(g, [])
            items.append(g)
            lb.insert("end", "%s   (%s)" % (g, ", ".join(vs[:8]) + (" …" if len(vs) > 8 else "")))
            if g.lower() in current:
                lb.selection_set("end")
        known = set(g.lower() for g in items)
        others = [x for x in self.vars[p.key].get().split() if x.lower() not in known]
        ttk.Label(win, text="Additional individual variables (e.g. mhd_analysis::rho_out):", padding=6).pack(anchor="w")
        extra = tk.StringVar(value=" ".join(others))
        ttk.Entry(win, textvariable=extra).pack(fill="x", padx=6)

        def ok():
            sel = [items[i] for i in lb.curselection()] + extra.get().split()
            self.vars[p.key].set(" ".join(sel))
            win.destroy()
        b = ttk.Frame(win, padding=6)
        b.pack(fill="x")
        ttk.Button(b, text="OK", command=ok).pack(side="right")
        ttk.Button(b, text="Cancel", command=win.destroy).pack(side="right", padx=6)

    def pick_dir(self, p):
        d = filedialog.askdirectory(initialdir=self.workdir.get())
        if d:
            try:
                d = os.path.relpath(d, self.workdir.get())
            except ValueError:
                pass
            self.vars[p.key].set(d)

    # ------------------------------------------------------------------ run
    def _ensure_saved(self):
        if not self.validate_all(quiet=True):
            return False
        if not self.par_path:
            messagebox.showinfo(APP, "Choose where to save the parameter file for this run.\n"
                                     "Output is written relative to that folder.")
            return self.save_par_as()
        return self.save_par()

    def _command(self, extra=()):
        exe = self.exe.get()
        n = int(self.nprocs.get() or 1)
        par = os.path.basename(self.par_path)
        if n > 1 or os.environ.get("SPECCOSMO_ALWAYS_MPIRUN"):
            return [self.mpirun.get(), "-np", str(n), exe] + list(extra) + [par]
        return [exe] + list(extra) + [par]

    def _start(self, cmd):
        self.log.insert("end", "$ %s\n" % " ".join(shlex.quote(c) for c in cmd), "info")
        env = dict(os.environ)
        env.setdefault("OMPI_MCA_rmaps_base_oversubscribe", "1")
        try:
            self.proc = subprocess.Popen(cmd, cwd=os.path.dirname(os.path.abspath(self.par_path)),
                                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1,
                                         env=env, start_new_session=True)
        except OSError as e:
            messagebox.showerror(APP, "Cannot start the simulation:\n%s\n\nCheck the executable and MPI launcher "
                                      "on the Run tab." % e)
            self.proc = None
            return
        self.run_btn.configure(state="disabled")
        self.stop_btn.configure(state="normal")
        self.kill_btn.configure(state="normal")
        self.status.set("Running (pid %d)…" % self.proc.pid)
        threading.Thread(target=self._reader, args=(self.proc,), daemon=True).start()

    def remote_log(self, msg):
        self.log.insert("end", "[remote] %s\n" % msg, "info")
        self.log.see("end")

    def remote_fetched(self, job, dest):
        self.status.set("Results of %s downloaded to %s" % (job["id"], dest))
        if messagebox.askyesno(APP, "Results downloaded to\n%s\n\nOpen the folder?" % dest):
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", dest])

    def run(self):
        if self.proc:
            return
        if not self._ensure_saved():
            return
        self.nb.select(0)
        stale = os.path.join(self.output_dir(), "STOP")  # left by an earlier Stop: would end this run at once
        if os.path.exists(stale):
            try:
                os.remove(stale)
            except OSError:
                pass
        self._start(self._command())

    def check_only(self):
        if self.proc:
            return
        if not self._ensure_saved():
            return
        self._start([self.exe.get(), "--check", os.path.basename(self.par_path)])

    def _reader(self, proc):
        for line in proc.stdout:
            self.q.put(line)
        proc.wait()
        self.q.put(None)

    def _poll(self):
        n = 0
        try:
            while n < 2000:
                line = self.q.get_nowait()
                n += 1
                if line is None:
                    code = self.proc.returncode if self.proc else 0
                    self.log.insert("end", "\n[finished with exit code %s]\n" % code, "info" if code == 0 else "err")
                    self.status.set("Finished (exit code %s)" % code)
                    self.proc = None
                    self.run_btn.configure(state="normal")
                    self.stop_btn.configure(state="disabled")
                    self.kill_btn.configure(state="disabled")
                    self.refresh_results()
                    continue
                tag = "err" if ("error" in line.lower() or "warning" in line.lower()) else None
                self.log.insert("end", line, tag)
        except queue.Empty:
            pass
        if n:  # also when the queue ran dry (the usual case), not only after 2000 lines
            self.log.see("end")
            if int(self.log.index("end-1c").split(".")[0]) > 20000:
                self.log.delete("1.0", "5000.0")
        self.after(150, self._poll)

    def stop(self):
        """Graceful stop: the driver checks for a STOP file every iteration."""
        if not self.proc:
            return
        d = self.output_dir()
        try:
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, "STOP"), "w").close()
            self.status.set("Stop requested; the run finishes the current step and writes a checkpoint.")
        except OSError:
            self.proc.send_signal(signal.SIGTERM)

    def kill(self):
        if self.proc and messagebox.askyesno(APP, "Kill the running simulation immediately?"):
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except Exception:
                self.proc.kill()

    def open_output(self):
        d = self.output_dir()
        if not os.path.isdir(d):
            messagebox.showinfo(APP, "%s does not exist yet." % d)
            return
        if sys.platform == "darwin":
            subprocess.Popen(["open", d])
        elif os.name == "nt":
            os.startfile(d)  # type: ignore[attr-defined]
        else:
            subprocess.Popen(["xdg-open", d])

    def on_close(self):
        if self.proc and not messagebox.askyesno(APP, "A simulation is running. Quit anyway? Its output goes to "
                                                     "this window, so it may stop when the window closes: use "
                                                     "Stop first to end it cleanly (with a checkpoint if enabled)."):
            return
        self.destroy()

    # ----------------------------------------------------------- job script
    def export_job(self):
        if not self._ensure_saved():
            return
        JobDialog(self)


class ScaleDialog(tk.Toplevel):
    """Ask for a custom box size; .result is the half-width in code units, or None."""

    def __init__(self, app, half_width):
        super().__init__(app)
        self.title("Custom box size")
        self.transient(app)
        self.resizable(False, False)
        self.result = None
        f = ttk.Frame(self, padding=12)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Box half-width (the grid spans −L … +L in x, y and z):").grid(
            row=0, column=0, columnspan=3, sticky="w")
        unit = "pc"
        for u in ("kpc", "Mpc", "Gpc"):
            if half_width >= scales.UNITS[u]:
                unit = u
        self.value = tk.StringVar(value="%.4g" % (half_width / scales.UNITS[unit]))
        self.unit = tk.StringVar(value=unit)
        e = ttk.Entry(f, textvariable=self.value, width=14)
        e.grid(row=1, column=0, sticky="w", pady=6)
        ttk.Combobox(f, textvariable=self.unit, values=list(scales.UNITS), state="readonly", width=12).grid(
            row=1, column=1, sticky="w", padx=6)
        self.info = ttk.Label(f, foreground="#666", wraplength=460, justify="left")
        self.info.grid(row=2, column=0, columnspan=3, sticky="w")
        ttk.Label(f, foreground="#666", wraplength=460, justify="left",
                  text="pc, kpc, Mpc and Gpc follow the example files' convention of %g code units per pc. "
                       "The perturbations are rescaled from the CMB calibration; there is no measured dT "
                       "below about 10 Mpc." % scales.CODE_UNITS_PER_PC).grid(
            row=3, column=0, columnspan=3, sticky="w", pady=(6, 0))
        b = ttk.Frame(f)
        b.grid(row=4, column=0, columnspan=3, sticky="e", pady=(10, 0))
        ttk.Button(b, text="Cancel", command=self.destroy).pack(side="right")
        ttk.Button(b, text="Apply", command=self.ok).pack(side="right", padx=6)
        for v in (self.value, self.unit):
            v.trace_add("write", lambda *a: self._update())
        self._update()
        self.bind("<Return>", lambda ev: self.ok())
        self.bind("<Escape>", lambda ev: self.destroy())
        e.focus_set()
        self.grab_set()
        self.wait_window()

    def _half_width(self):
        try:
            hw = float(self.value.get()) * scales.UNITS[self.unit.get()]
        except (ValueError, KeyError):
            return None
        import math
        return hw if hw > 0 and math.isfinite(hw) else None

    def _update(self):
        hw = self._half_width()
        self.info.configure(text=scales.describe(hw) if hw else "Enter a positive number.")

    def ok(self):
        hw = self._half_width()
        if hw:
            self.result = hw
            self.destroy()


class JobDialog(tk.Toplevel):
    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title("Cluster job script")
        self.v = {k: tk.StringVar(value=v) for k, v in [
            ("scheduler", "SLURM"), ("jobname", os.path.splitext(os.path.basename(app.par_path))[0][:30]),
            ("nodes", "1"), ("ntasks", app.nprocs.get()), ("cpus", "1"), ("walltime", "24:00:00"),
            ("partition", ""), ("account", ""), ("modules", "gcc openmpi fftw hdf5"),
            ("exe", app.exe.get()), ("launcher", "srun"), ("restart", "yes")]}
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        rows = [("Scheduler", "scheduler", ["SLURM", "PBS"]), ("Job name", "jobname", None),
                ("Nodes", "nodes", None), ("MPI tasks (total)", "ntasks", None),
                ("CPUs per task (OpenMP)", "cpus", None), ("Wall time (hh:mm:ss)", "walltime", None),
                ("Partition / queue", "partition", None), ("Account / project", "account", None),
                ("Modules to load", "modules", None), ("speccosmo executable on the cluster", "exe", None),
                ("MPI launcher", "launcher", ["srun", "mpirun", "mpiexec"]),
                ("Resume automatically from checkpoints", "restart", ["yes", "no"])]
        for i, (lab, key, choices) in enumerate(rows):
            ttk.Label(f, text=lab).grid(row=i, column=0, sticky="w", pady=2)
            if choices:
                ttk.Combobox(f, textvariable=self.v[key], values=choices, state="readonly", width=40).grid(
                    row=i, column=1, sticky="we")
            else:
                ttk.Entry(f, textvariable=self.v[key], width=44).grid(row=i, column=1, sticky="we")
        f.columnconfigure(1, weight=1)
        ttk.Label(f, foreground="#666", wraplength=520, justify="left",
                  text="Copy the parameter file and this script to the cluster, then submit it with "
                       "sbatch (SLURM) or qsub (PBS). With automatic resume, resubmitting the same script "
                       "continues from the latest checkpoint.").grid(row=len(rows), column=0, columnspan=2,
                                                                     sticky="w", pady=6)
        b = ttk.Frame(f)
        b.grid(row=len(rows) + 1, column=0, columnspan=2, sticky="e")
        ttk.Button(b, text="Cancel", command=self.destroy).pack(side="right")
        ttk.Button(b, text="Save script…", command=self.save).pack(side="right", padx=6)

    def script(self):
        g = {k: v.get().strip() for k, v in self.v.items()}
        par = os.path.basename(self.app.par_path)
        launch = {"srun": "srun", "mpirun": "mpirun -np %s" % g["ntasks"], "mpiexec": "mpiexec -n %s" % g["ntasks"]}[
            g["launcher"]]
        L = ["#!/bin/bash"]
        if g["scheduler"] == "SLURM":
            L += ["#SBATCH --job-name=%s" % g["jobname"], "#SBATCH --nodes=%s" % g["nodes"],
                  "#SBATCH --ntasks=%s" % g["ntasks"], "#SBATCH --cpus-per-task=%s" % g["cpus"],
                  "#SBATCH --time=%s" % g["walltime"], "#SBATCH --output=%s.%%j.out" % g["jobname"]]
            if g["partition"]:
                L.append("#SBATCH --partition=%s" % g["partition"])
            if g["account"]:
                L.append("#SBATCH --account=%s" % g["account"])
            L += ["", "cd \"$SLURM_SUBMIT_DIR\""]
        else:
            ppn = max(1, int(g["ntasks"]) // max(1, int(g["nodes"])))
            L += ["#PBS -N %s" % g["jobname"], "#PBS -l nodes=%s:ppn=%d" % (g["nodes"], ppn),
                  "#PBS -l walltime=%s" % g["walltime"], "#PBS -j oe"]
            if g["partition"]:
                L.append("#PBS -q %s" % g["partition"])
            if g["account"]:
                L.append("#PBS -A %s" % g["account"])
            L += ["", "cd \"$PBS_O_WORKDIR\""]
            if g["launcher"] == "srun":
                launch = "mpirun -np %s" % g["ntasks"]
        L.append("")
        if g["modules"]:
            L.append("module load %s 2>/dev/null || true" % g["modules"])
        L += ["export OMP_NUM_THREADS=%s" % g["cpus"], ""]
        # stop cleanly (with a checkpoint) shortly before the wall time limit
        try:
            h, m, s = [int(x) for x in g["walltime"].split(":")]
            minutes = max(1, h * 60 + m + s // 60 - 10)
        except ValueError:
            minutes = 0
        extra = []
        if g["restart"] == "yes":
            extra.append("IO::recover = \"auto\"")
            extra.append("IO::recover_dir = \"%s\"" % self.app.vars["IOUtil::checkpoint_dir"].get())
            extra.append("IOUtil::checkpoint_on_terminate = \"yes\"")
        if minutes:
            extra.append("# stop 10 minutes before the wall time limit, writing a checkpoint")
            extra.append("Cactus::max_runtime = %d" % minutes)
            if self.app.vars["Cactus::terminate"].get() not in ("runtime", "any", "all"):
                extra.append("Cactus::terminate = \"any\"")
        if extra:
            L.append("PAR=%s.job.par" % os.path.splitext(par)[0])
            L.append("cp %s \"$PAR\"" % shlex.quote(par))
            L.append("cat >> \"$PAR\" <<'EOF'")
            L += extra
            L.append("EOF")
        else:
            L.append("PAR=%s" % shlex.quote(par))
        L += ["", "%s %s \"$PAR\"" % (launch, shlex.quote(g["exe"]))]
        return "\n".join(L) + "\n"

    def save(self):
        base = os.path.splitext(self.app.par_path)[0]
        ext = ".slurm" if self.v["scheduler"].get() == "SLURM" else ".pbs"
        fn = filedialog.asksaveasfilename(initialfile=os.path.basename(base) + ext,
                                          initialdir=os.path.dirname(self.app.par_path))
        if not fn:
            return
        with open(fn, "w") as fh:
            fh.write(self.script())
        os.chmod(fn, 0o755)
        self.app.status.set("Wrote %s" % fn)
        self.destroy()


def main():
    import argparse
    ap = argparse.ArgumentParser(description="SpecCosmo graphical front end")
    ap.add_argument("parfile", nargs="?", help="parameter file to open")
    ap.add_argument("--schema", help="parameter schema (params_schema.json from the build)")
    args = ap.parse_args()
    schema = args.schema or find_schema()
    if not schema:
        sys.exit("Cannot find params_schema.json. Build SpecCosmo first (it is generated in build/generated/) "
                 "or pass --schema.")
    app = App(schema, args.parfile)
    if sys.platform == "darwin":  # a .par double-clicked in Finder, or dropped on the Dock icon
        def open_documents(*paths):
            pars = [p for p in paths if p.lower().endswith(".par")]
            if pars:
                app.load_par(pars[-1])
        app.createcommand("::tk::mac::OpenDocument", open_documents)
    app.mainloop()


if __name__ == "__main__":
    main()
