"""Help window for the SpecCosmo GUI: a guide for people new to the code.

Tabs: getting started, a searchable reference of every input parameter (generated from the same
schema as the form, so it is always complete), what is still "Cactus" about SpecCosmo, remote
runs (where files are kept), and performance switches. Only tkinter is needed.
"""
import tkinter as tk
from tkinter import ttk

# One paragraph per thorn: what it is for, and whether it is physics or replaced infrastructure.
THORN_INFO = {
    "SpecGRMHD": "Physics. Evolves space-time (BSSN form of Einstein's equations) together with the "
                 "relativistic magneto-hydrodynamics of the plasma and, optionally, a dark-matter fluid. "
                 "Chooses the derivative method (Spectral = FFT, or finite differences), the gauge "
                 "(lapse and shift evolution), resistivity, divergence cleaning, artificial viscosity and "
                 "shock reconstruction.",
    "MHD_INIT": "Physics. Sets up the initial data: the space-time (initial_data), its gauge "
                "(initial_gauge, gauge_condition), the plasma state (initial_mhd) with density, "
                "temperature and magnetic field, the perturbation spectra and amplitudes, and the "
                "physical size of the grid (xmin0 ... zmax0).",
    "MHD_Analysis": "Physics. Diagnostics computed during the run: averages and spectra, the "
                    "electroweak and QCD phase transitions, cosmic expansion of the grid, and optional "
                    "cleaning of scalar noise.",
    "MoL": "Method of Lines: the time integrator. The physics thorns only compute time derivatives "
           "(right-hand sides); MoL combines them into a time step. RK45CK is an adaptive Runge-Kutta "
           "method (6 stages per step) that changes the step size to keep the error below "
           "maximum_relative_error.",
    "Cactus": "Cactus infrastructure, replaced by SpecCosmo's own runtime. Run control: when to stop "
              "(terminate, cctk_itlast, cctk_final_time, max_runtime) and the start time.",
    "Carpet": "Cactus infrastructure (the 'driver'), replaced by SpecCosmo's runtime. Here: number of "
              "grid points (global_nx/ny/nz, ghost points included) and ghost_size. SpecCosmo uses one "
              "uniform grid; mesh-refinement settings are accepted but have no effect.",
    "PeriodicCarpet": "Cactus infrastructure, replaced. Which directions are periodic.",
    "CartGrid3D": "Cactus infrastructure, replaced. The coordinate ranges of the grid (xmin ... zmax) "
                  "and how they are specified (type).",
    "Time": "Cactus infrastructure, replaced. How the time step is chosen (a given value, or from the "
            "grid spacing with the factor dtfac).",
    "IOUtil": "Cactus infrastructure, replaced. Output directory, default output frequency, "
              "checkpointing (saving the full state to restart later) and recovery.",
    "IOBasic": "Cactus infrastructure, replaced. Progress information printed to the screen.",
    "CarpetIOHDF5": "Cactus infrastructure, replaced. 3-D output of grid variables in HDF5 files (with "
                    "an XDMF index for ParaView and VisIt).",
    "CarpetIOASCII": "Cactus infrastructure, replaced. Text output along lines (1-D), planes (2-D) or "
                     "the whole grid (3-D).",
    "CarpetIOScalar": "Cactus infrastructure, replaced. Time series of reductions (minimum, maximum, "
                      "average, norms) of grid variables, as text.",
    "IOSpectrum": "SpecCosmo output (not from Cactus). Shell-averaged Fourier power spectra of the HDF5 "
                  "output variables, written whenever HDF5 output is written: spectra/<name>.spectrum.asc "
                  "(one block per output time) and spectra.h5. x, y, z components of a vector (e.g. "
                  "b_x_out, b_y_out, b_z_out) give one vector spectrum, split into longitudinal and "
                  "transverse parts. Each spectrum records the time, scale factor and age of the universe.",
    "NaNChecker": "Cactus infrastructure, replaced. Stops (or warns) when a variable becomes NaN.",
    "CarpetLib": "Cactus infrastructure; accepted for compatibility only.",
    "CarpetRegrid2": "Cactus infrastructure (mesh refinement); accepted for compatibility only.",
}

# Known problems tied to a parameter (README "Notes on the physics code"), shown in its entry.
PARAM_NOTES = {
    "SpecGRMHD::diff": "Known problem: \"Spectral_1d\" crashes (README note 9). \"Spectral\" is the tested "
                       "choice.",
    "MHD_Analysis::keep_flat": "Known problem: with \"yes\", the averages used to keep the universe flat are "
                               "taken per MPI process, so results depend on the number of processes "
                               "(README note 2).",
    "MHD_INIT::random": "Known problem: the random numbers in the initial-data routines (spec_init, "
                        "frw_linear, frw_rot) are not seeded per grid point, so initial perturbations that "
                        "use them change with the number of MPI processes (README note 1).",
    "SpecGRMHD::fix_lapse": "Note: with \"yes\" the lapse's earlier time levels start at zero, which causes "
                            "harmless NaN warnings in the first steps; Carpet::init_fill_timelevels = \"yes\" "
                            "avoids them (README note 8).",
}

GETTING_STARTED = """\
GETTING STARTED

SpecCosmo simulates the early universe: general-relativistic magneto-hydrodynamics of the \
primordial plasma (with optional dark matter) on a periodic 3-D grid, with Einstein's equations \
solved alongside.

1. Start from a parameter set.
   File > New (defaults: Biermann 128³) loads the standard Biermann-battery setup. File > Open \
reads an existing .par file (Cactus parameter files work unchanged).
   "Physical scale" (top bar) sets the box size and rescales the initial perturbations. The \
default, CMB, is the calibrated setup: a box of half-width 29 Gpc (58 Gpc across) with dT/T = 4.0e-5 at \
recombination on the Planck 2018 background. Mpc, kpc and pc shrink the box; the scalar \
amplitudes then follow the Planck tilt, k^((n_s-1)/2) with n_s = 0.9649, ts_ratio keeps the \
tensors flat, and the EW/QCD velocities and the background stay the same. A seed magnetic field \
(maxbb, 0 by default) follows the causal spectrum of a field made by a phase transition, \
P_B ~ k^2: switching scale multiplies it by (L_old/L_new)^2.5, e.g. 1.0 at the CMB scale becomes \
1.4e11 at the Mpc scale. Mpc, kpc and pc are \
half-widths (the pc box spans -1 ... +1 pc). "Custom box size" takes any half-width. These smaller scales are extrapolations: dT is only measured above about 10 Mpc. \
Any parameter can still be edited on the tabs afterwards. \
rho_pert, rho_dark_pert, temp_pert, maxvel_EW, maxvel_QCD and maxbb are rms amplitudes (fractional \
perturbation, rms speed, rms field), so the same values give the same perturbation strength at \
every resolution. ts_ratio is the rms tensor/scalar amplitude ratio: rms h+ = rms hx = ts_ratio x rho_pert.

2. Edit the parameters.
   The tabs group them: Grid & Time, Initial Data, Evolution, Time Integration, Analysis, Output, \
Other. Hover over a name for its description and allowed values; double-click a name to open it \
in this guide. Names in blue differ from the code's built-in default; right-click a name to reset \
it ("Reset to default"), and File > Revert to saved discards every change since the last save. \
"Search parameters" filters all tabs and shows the number of matches on each tab. "Validate" checks \
every value against its allowed range.
   The tabs leave out parameters that have no effect in this version or that the app sets itself \
(MoL's step counts follow the chosen ODE method), and the choice lists offer only options that run. \
A parameter file that sets any of these still keeps them; options the app does not offer are kept \
with a warning.

3. Save and run.
   Save writes a normal text parameter file. On the Run tab choose the number of MPI processes \
and press "Start simulation"; the output appears live. "Check parameters" validates and prints the schedule without \
running. For a cluster, use "Run on a remote computer" (see the Remote runs tab) or File > Export \
cluster job script.

4. Look at the results.
   The Results tab lists the output files and plots scalar time series and power spectra. 3-D \
HDF5 output opens in ParaView or VisIt through the .xmf files next to it, and in Python with \
kuibit (SimDir("output_directory")) or h5py. IOHDF5::out_when writes output at chosen times, \
scale factors or ages instead of every N iterations; cosmology.asc maps iterations to time, \
scale factor and age.

TIPS
• Memory grows with the number of grid points: about 2 GB at 64³ and 16 GB at 128³.
• With several MPI processes the grid is split along z; use a process count that divides the \
number of interior z points (global_nz − 2·ghost_size).
• Turn on checkpointing (Output tab) for long runs, so a run can be continued after it stops.
"""

CACTUS = """\
WHAT IS STILL "CACTUS" ABOUT SPECCOSMO

SpecCosmo was written as a set of modules ("thorns") for the Cactus framework \
(einsteintoolkit.org). This program runs the same physics code without Cactus: a small runtime \
built into SpecCosmo provides what the thorns expect from Cactus. Nothing from Cactus needs to \
be installed. Several Cactus ideas and names remain visible:

THORNS
The physics lives in four thorns, which still build inside Cactus too:
  SpecGRMHD      evolution of space-time, plasma and dark matter
  MHD_INIT       initial data
  MHD_Analysis   diagnostics
  MoL            time integration (Method of Lines)
All other thorn names you see (Cactus, Carpet, CartGrid3D, Time, IOUtil, CarpetIOHDF5, \
NaNChecker, ...) belonged to Cactus infrastructure. SpecCosmo's runtime replaces them but keeps \
their parameter names, so parameter files work in both. Parameters marked "accepted for \
compatibility" (mostly mesh refinement) have no effect here.

PARAMETER FILES (.par)
One assignment per line:   Thorn::parameter = value
Thorn names are not case sensitive; # starts a comment; strings are in double quotes; booleans \
are yes/no. "ActiveThorns" lines from Cactus files are ignored (all thorns are always active). \
Parameters not mentioned keep their default.
A parameter's "access" (global, restricted, private) is Cactus bookkeeping about which thorns may \
read it; it does not matter for using SpecCosmo.

GRID, GRID FUNCTIONS AND GHOST POINTS
The domain is a uniform, periodic 3-D grid. Every field (density, metric, magnetic field, ...) is a \
"grid function": one value per grid point. Variables are organised in "groups" (e.g. \
SpecGRMHD::bb is the magnetic field bb_x, bb_y, bb_z); output parameters accept group or variable \
names. Carpet::global_nx/ny/nz count all points including "ghost points": ghost_size extra layers \
on each side that hold copies from the opposite side (periodicity). So 132³ with ghost_size 2 \
means 128³ interior points.
Some variables keep several "time levels" (the current value and earlier ones), as in Cactus.

TIME STEPPING
Each "iteration" is one time step. MoL calls the physics thorns' right-hand-side routines several \
times per step (6 stages for RK45CK) and combines them. cctk_time is the simulation time, \
cctk_iteration the step number; Cactus::cctk_itlast or cctk_final_time end the run.

SCHEDULE
Cactus runs routines in named phases ("bins"): STARTUP, BASEGRID, INITIAL (initial data), EVOL \
(time steps; MoL's groups inside it), ANALYSIS (diagnostics), TERMINATE. The thorns' \
schedule.ccl files say which routine runs where; "Check parameters" on the Run tab prints the resulting \
schedule. At the end of every run a timer report shows the time spent in each routine.

OUTPUT AND CHECKPOINTS
Output is controlled by the IO thorns' parameters, all with an "every N iterations" setting and a \
list of variables:
  CarpetIOHDF5   3-D HDF5 files (+ .xmf index for ParaView/VisIt)
  CarpetIOASCII  1-D/2-D/3-D text output
  CarpetIOScalar time series of reductions (min, max, average, norms)
  IOBasic        progress lines on the screen
  IOSpectrum     power spectra of the HDF5 variables (SpecCosmo's own, not from Cactus)
IOUtil::out_every is the default frequency for all of them (-1 = off). A checkpoint \
(IOUtil::checkpoint_every, checkpoint_on_terminate) saves the complete state in an HDF5 file; \
IOUtil::recover continues a run from it, also on a different number of processes.

NAMES IN THE CODE
Prefixes like CCTK_ (CCTK_REAL, CCTK_INT, CCTK_Equals) and files ending in .ccl \
(param.ccl, interface.ccl, schedule.ccl) are Cactus conventions in the physics source. \
param.ccl defines the parameters shown in this program, with their descriptions and ranges.

UNITS
Units are those of the physics thorns' parameters; the descriptions say where they are fixed \
(e.g. MHD_INIT::itime in seconds, iBx in Gauss).
"""

REMOTE = """\
REMOTE RUNS: WHERE THE FILES ARE

Run tab > "Run on a remote computer" runs on a Slurm or PBS cluster, or on any Linux machine \
reachable with ssh. Nothing has to be installed there first.

ON THE REMOTE COMPUTER (in the work directory you set for it)
  .speccosmo/runtimes/<version>/   the SpecCosmo source, uploaded once per version, and its build
                                   (cluster modules, or a private conda toolchain built there)
  runs/<name>-<time>-<id>/         one directory per job: the parameter file (run.par), the job
                                   script, the log, ALL output, and checkpoints
The output stays on the remote computer while the job runs and afterwards, until you delete it.

ON THIS COMPUTER
  ~/.speccosmo/remotes.json        the computers you added (host, work directory, scheduler, ...)
  ~/.speccosmo/jobs.json           the jobs you submitted, so the program can find them again
  wherever you choose              copies made with "Fetch results…" (Remote jobs… window)
"Fetch results…" copies the run directory with tar over ssh. Checkpoints are left on the \
remote computer (they are large and only needed there to resume); "Resume" continues a job from \
its last checkpoint remotely.

ANALYZING WITHOUT DOWNLOADING
Results tab > Source: pick a remote job (or "Analyze (no download)" in the Remote jobs… window). \
The remote computer reads the output itself, with a small script sent over ssh each time (it \
needs python3 there; nothing is installed), and sends back only what is shown:
  file list                        names and sizes of the scalar, 1D and spectrum files
  plot                             scalar series thinned to at most 2000 points, the last 1D output
                                   block, or up to 8 spectrum times
  Summary                          the latest scale factor, age, background age and age check,
                                   Hubble rate, maximum fluid speed (vmag_max), density contrast,
                                   dT/T, |B|, the scale-factor printouts and NaN warnings in the log
X axis switches scalar plots between time, scale factor and age (matched by iteration); axes turn \
logarithmic when the data span more than three decades. This works while the job runs. The same \
from a terminal: speccosmo_remote.py analyze JOB [summary | list | get FILE].

ssh uses your own keys, agent and ~/.ssh/config; no password is stored. On sites with two-factor \
login, connect once in a Terminal; the connection is then shared for 10 minutes.
"""

PERFORMANCE = """\
PERFORMANCE SWITCHES (environment variables)

Usually nothing needs to be set. For tests and comparisons:

SPECCOSMO_DERIV=original   use SpecGRMHD's own FFT routines for spectral derivatives instead of
                           the faster engine (results agree to round-off)
SPECCOSMO_GPU=0            never use an NVIDIA GPU;  =1  stop if none is usable
SPECCOSMO_GPU_PHYSICS=0    with a GPU: keep the physics on the CPU, only derivatives on the GPU
SPECCOSMO_DERIV_TIMING=1   print how much time the spectral derivatives took
SPECCOSMO_NANCHECK=1       report which routine first makes a variable NaN (slow; debugging only)

GPUs: Linux builds with CUDA use an NVIDIA GPU when one is present. With one MPI process the \
whole time step runs on the GPU; with several processes only the derivatives do. Double-precision \
GPUs (A100, H100) are the useful ones. The macOS app runs on the CPU.
"""


class HelpWindow(tk.Toplevel):
    """One help window per application; show(app, param_key) brings it up at a parameter."""
    _instance = None

    @classmethod
    def show(cls, app, param_key=None, tab=None):
        w = cls._instance
        if w is None or not w.winfo_exists():
            w = cls._instance = cls(app)
        w.deiconify()
        w.lift()
        w.focus_set()
        if param_key:
            w.nb.select(w.param_tab)
            w.select_param(param_key)
        elif tab:
            w.nb.select(w.tabs[tab])
        return w

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title("SpecCosmo guide")
        self.geometry("1000x720")
        self.nb = ttk.Notebook(self)
        self.nb.pack(fill="both", expand=True, padx=6, pady=6)
        self.tabs = {}
        self.tabs["start"] = self._text_tab("Getting started", GETTING_STARTED)
        self.param_tab = self._build_params()
        self.tabs["params"] = self.param_tab
        self.tabs["cactus"] = self._text_tab("Cactus concepts", CACTUS)
        self.tabs["remote"] = self._text_tab("Remote runs", REMOTE)
        self.tabs["performance"] = self._text_tab("Performance", PERFORMANCE)
        self.bind("<Escape>", lambda e: self.withdraw())

    # -- plain text pages
    def _text_tab(self, title, text):
        f = ttk.Frame(self.nb)
        self.nb.add(f, text=title)
        t = tk.Text(f, wrap="word", padx=12, pady=10, relief="flat", font=("TkDefaultFont", 12))
        sb = ttk.Scrollbar(f, orient="vertical", command=t.yview)
        t.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        t.pack(side="left", fill="both", expand=True)
        t.tag_configure("h", font=("TkDefaultFont", 13, "bold"), spacing1=10, spacing3=4)
        t.tag_configure("mono", font=("TkFixedFont", 11))
        for line in text.splitlines(True):
            s = line.strip()
            if s and s == s.upper() and any(c.isalpha() for c in s):
                t.insert("end", line, "h")
            elif line.startswith("  ") or "   " in line.rstrip():
                t.insert("end", line, "mono")
            else:
                t.insert("end", line)
        t.configure(state="disabled")
        return f

    # -- parameter reference
    def _build_params(self):
        f = ttk.Frame(self.nb)
        self.nb.add(f, text="Parameters")
        left = ttk.Frame(f)
        left.pack(side="left", fill="y", padx=(4, 0), pady=4)
        self.search = tk.StringVar()
        row = ttk.Frame(left)
        row.pack(fill="x")
        ttk.Label(row, text="Search:").pack(side="left")
        e = ttk.Entry(row, textvariable=self.search, width=28)
        e.pack(side="left", padx=4)
        self.search.trace_add("write", lambda *a: self._fill_tree())
        self.only_physics = tk.BooleanVar(value=False)
        ttk.Checkbutton(left, text="Physics thorns only", variable=self.only_physics,
                        command=self._fill_tree).pack(anchor="w", pady=2)
        tf = ttk.Frame(left)
        tf.pack(fill="y", expand=True)
        self.tree = ttk.Treeview(tf, show="tree", selectmode="browse", height=30)
        sb = ttk.Scrollbar(tf, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=sb.set)
        self.tree.column("#0", width=300)
        self.tree.pack(side="left", fill="y", expand=True)
        sb.pack(side="right", fill="y")
        self.tree.bind("<<TreeviewSelect>>", lambda e: self._show_selected())

        right = ttk.Frame(f)
        right.pack(side="left", fill="both", expand=True, padx=6, pady=4)
        self.detail = tk.Text(right, wrap="word", padx=10, pady=8, relief="flat", font=("TkDefaultFont", 12))
        self.detail.pack(fill="both", expand=True)
        self.detail.tag_configure("h", font=("TkDefaultFont", 15, "bold"), spacing3=6)
        self.detail.tag_configure("k", font=("TkDefaultFont", 12, "bold"))
        self.detail.tag_configure("mono", font=("TkFixedFont", 11))
        self.detail.tag_configure("note", foreground="#8a4b00")
        self.goto_btn = ttk.Button(right, text="Show in form", command=self._goto)
        self.goto_btn.pack(anchor="e", pady=4)

        self.physics = {t["thorn"] for t in self.app.model.thorns if not t.get("infrastructure")}
        self._fill_tree()
        return f

    def _fill_tree(self):
        q = self.search.get().strip().lower()
        self.tree.delete(*self.tree.get_children())
        for t in self.app.model.thorns:
            th = t["thorn"]
            if self.only_physics.get() and th not in self.physics:
                continue
            ps = self.app.model.by_thorn.get(th, [])
            if not ps:
                continue
            hits = [p for p in ps if not q or q in p.name.lower() or q in p.desc.lower() or q in th.lower()]
            if not hits:
                continue
            label = th + ("" if th in self.physics else "  (infrastructure)")
            self.tree.insert("", "end", iid="thorn:" + th, text=label, open=bool(q))
            for p in sorted(hits, key=lambda p: p.name.lower()):
                self.tree.insert("thorn:" + th, "end", iid=p.key, text=p.name)

    def select_param(self, key):
        if not self.tree.exists(key):
            self.search.set("")
            self.only_physics.set(False)
            self._fill_tree()
        if self.tree.exists(key):
            self.tree.item(self.tree.parent(key), open=True)
            self.tree.selection_set(key)
            self.tree.see(key)

    def _param(self, key):
        th, _, name = key.partition("::")
        for p in self.app.model.by_thorn.get(th, []):
            if p.name == name:
                return p
        return None

    def _show_selected(self):
        sel = self.tree.selection()
        if not sel:
            return
        key = sel[0]
        d = self.detail
        d.configure(state="normal")
        d.delete("1.0", "end")
        if key.startswith("thorn:"):
            th = key[6:]
            d.insert("end", th + "\n", "h")
            d.insert("end", THORN_INFO.get(th, "") + "\n\n")
            n = len(self.app.model.by_thorn.get(th, []))
            d.insert("end", "%d parameters. Select one on the left." % n)
            self.goto_btn.state(["disabled"])
        else:
            p = self._param(key)
            self._describe(p)
            self.goto_btn.state(["!disabled"])
        d.configure(state="disabled")

    def _describe(self, p):
        d = self.detail
        d.insert("end", "%s::%s\n" % (p.thorn, p.name), "h")
        d.insert("end", (p.desc or "(no description in the thorn's param.ccl)") + "\n\n")
        cur = self.app.vars.get(p.key)
        rows = [("Type", {"REAL": "real number", "INT": "integer", "BOOLEAN": "yes / no",
                          "KEYWORD": "one of a list of words", "STRING": "text"}.get(p.type, p.type)),
                ("Default", str(p.default)),
                ("Current value", cur.get() if cur is not None else "")]
        for k, v in rows:
            d.insert("end", "%-15s" % (k + ":"), "k")
            d.insert("end", v + "\n")
        if p.ranges:
            d.insert("end", "\nAllowed values:\n", "k")
            for r in p.ranges:
                d.insert("end", "  %s" % r["range"], "mono")
                d.insert("end", ("  —  " + r["desc"] if r.get("desc") else "") + "\n")
            if p.type in ("REAL", "INT"):
                d.insert("end", "(ranges: a:b is from a to b, * means unbounded, ( or ) excludes the end)\n")
        if p.thorn not in self.physics:
            d.insert("end", "\nThis is a Cactus infrastructure parameter, handled by SpecCosmo's own runtime.\n",
                     "note")
        compat = getattr(self.app, "compat_only", set())
        if (p.thorn, p.name) in compat:
            d.insert("end", "Accepted for compatibility with Cactus parameter files; it has no effect here.\n", "note")
        if p.key in PARAM_NOTES:
            d.insert("end", "\n" + PARAM_NOTES[p.key] + "\n", "note")
        d.insert("end", "\nIn a parameter file:\n", "k")
        val = cur.get() if cur is not None else p.default
        if p.type in ("STRING", "KEYWORD"):
            val = '"%s"' % val
        d.insert("end", "  %s::%s = %s\n" % (p.thorn, p.name, val), "mono")
        info = THORN_INFO.get(p.thorn)
        if info:
            d.insert("end", "\nAbout %s: " % p.thorn, "k")
            d.insert("end", info + "\n")

    def _goto(self):
        sel = self.tree.selection()
        if sel and not sel[0].startswith("thorn:") and hasattr(self.app, "goto_param"):
            self.app.goto_param(sel[0])
