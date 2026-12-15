"""Remote-run panels for the SpecCosmo GUI: a "Run on a remote computer" section for the Run tab,
a dialog to manage remote computers and a window that lists remote jobs.

All network work happens in background threads; results come back through Tk's event loop."""
import os
import queue
import sys
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import speccosmo_remote as R

APP = "SpecCosmo"
FINAL_PREFIXES = ("COMPLETED", "FAILED", "ENDED", "NOT STARTED", "MISSING", "CANCELLED", "TIMEOUT")


_results = queue.Queue()
_pumping = set()


def _pump(root):
    """Runs in the Tk thread: deliver results that background threads queued."""
    try:
        while True:
            fn, arg = _results.get_nowait()
            try:
                fn(arg)
            except tk.TclError:
                pass  # the window it belonged to was closed meanwhile
            except Exception as e:  # noqa: BLE001 - keep delivering later results
                print("SpecCosmo: error in a background-task callback: %r" % (e,), file=sys.stderr)
    except queue.Empty:
        pass
    root.after(100, _pump, root)


def run_bg(widget, work, done=None, fail=None):
    """Run work() in a thread; then call done(result) or fail(exception) in the Tk thread.
    Tk must not be called from other threads, so results travel through a queue."""
    root = widget
    while root.master is not None:  # the Tk root window owns the timer
        root = root.master
    if id(root) not in _pumping:
        _pumping.add(id(root))
        root.after(100, _pump, root)
    if fail is None:
        def fail(e, widget=widget):
            messagebox.showerror(APP, str(e), parent=widget if widget.winfo_exists() else None)

    def target():
        try:
            res = work()
        except Exception as e:  # noqa: BLE001 - shown to the user
            _results.put((fail, e))
            return
        if done:
            _results.put((done, res))
    threading.Thread(target=target, daemon=True).start()


class RemotePanel(ttk.LabelFrame):
    """Section of the Run tab: choose a remote computer and submit the current parameter file."""

    def __init__(self, master, app):
        super().__init__(master, text="Run on a remote computer (cluster or Linux machine; nothing to install there)",
                         padding=8)
        self.app = app
        self.remote = tk.StringVar()
        self.nprocs = tk.StringVar(value="4")
        self.nodes = tk.StringVar(value="1")
        self.walltime = tk.StringVar(value="01:00:00")
        self.partition = tk.StringVar()
        self.account = tk.StringVar()
        self.gpus = tk.StringVar(value="0")
        r0 = ttk.Frame(self)
        r0.pack(fill="x")
        ttk.Label(r0, text="Remote computer").pack(side="left")
        self.combo = ttk.Combobox(r0, textvariable=self.remote, state="readonly", width=28)
        self.combo.pack(side="left", padx=4)
        self.combo.bind("<<ComboboxSelected>>", lambda e: self._profile_defaults())
        ttk.Button(r0, text="Manage…", command=self.manage).pack(side="left")
        ttk.Button(r0, text="Remote jobs…", command=self.jobs).pack(side="right")
        r1 = ttk.Frame(self)
        r1.pack(fill="x", pady=(6, 0))
        for lab, var, w in (("MPI processes", self.nprocs, 6), ("Nodes", self.nodes, 4),
                            ("Wall time", self.walltime, 10), ("Partition/queue", self.partition, 12),
                            ("Account", self.account, 12), ("GPUs per node", self.gpus, 4)):
            ttk.Label(r1, text=lab).pack(side="left", padx=(0, 3))
            ttk.Entry(r1, textvariable=var, width=w).pack(side="left", padx=(0, 10))
        r2 = ttk.Frame(self)
        r2.pack(fill="x", pady=(6, 0))
        self.submit_btn = ttk.Button(r2, text="⇪ Submit to remote computer", command=self.submit)
        self.submit_btn.pack(side="left")
        ttk.Label(r2, foreground="#666", wraplength=760, justify="left",
                  text="The first job on a computer uploads and compiles SpecCosmo there (several minutes, "
                       "reused afterwards). Results stay on the remote computer until you fetch them from "
                       "Remote jobs. GPU runs need an NVIDIA cluster; 0 runs on CPUs.").pack(side="left", padx=10)
        self.refresh()

    def refresh(self):
        names = sorted(R.profiles())
        self.combo["values"] = names
        if self.remote.get() not in names:
            self.remote.set(names[0] if names else "")
        self._profile_defaults()

    def _profile_defaults(self):
        name = self.remote.get()
        if not name:
            return
        p = R.get_profile(name)
        changed = name != getattr(self, "_defaults_for", None)
        self._defaults_for = name
        # a different computer: its own partition and account (another cluster's would be rejected)
        if changed or not self.partition.get():
            self.partition.set(p.get("partition") or "")
        if changed or not self.account.get():
            self.account.set(p.get("account") or "")

    def log(self, msg):
        _results.put((self.app.remote_log, msg))  # may be called from a worker thread

    def submit(self):
        name = self.remote.get()
        if not name:
            messagebox.showinfo(APP, "Add a remote computer first (Manage…).", parent=self)
            self.manage()
            return
        if not self.app._ensure_saved():
            return
        try:
            n, nodes = int(self.nprocs.get()), int(self.nodes.get())
            R._walltime_minutes(self.walltime.get())
        except ValueError:
            messagebox.showerror(APP, "MPI processes and nodes must be whole numbers and the wall time "
                                      "HH:MM:SS (or D-HH:MM:SS).", parent=self)
            return
        gpus = self.gpus.get().strip()
        gpus = None if gpus == "" else gpus  # empty: the computer's setting; "0": CPUs even if it has GPUs
        par = self.app.par_path
        self.submit_btn.configure(state="disabled")
        self.app.status.set("Submitting to %s…" % name)
        self.log("submitting %s to %s" % (os.path.basename(par), name))

        # read the form here: Tk variables must not be touched from the worker thread
        walltime, partition, account = self.walltime.get(), self.partition.get() or None, self.account.get() or None

        def work():
            return R.submit(name, par, nprocs=n, nodes=nodes, walltime=walltime, partition=partition,
                            account=account, gpus=gpus, log=self.log)

        def done(job):
            self.submit_btn.configure(state="normal")
            self.app.status.set("Submitted %s (%s id %s)" % (job["id"], job["scheduler"], job["sched_id"]))
            JobsWindow.open(self.app)

        def fail(e):
            self.submit_btn.configure(state="normal")
            self.app.status.set("Remote submission failed")
            self.log("error: %s" % e)
            messagebox.showerror(APP, "Submission to %s failed:\n\n%s" % (name, e), parent=self)

        run_bg(self, work, done, fail)

    def manage(self):
        RemotesDialog(self.app, on_change=self.refresh)

    def jobs(self):
        JobsWindow.open(self.app)


class RemotesDialog(tk.Toplevel):
    FIELDS = [("host", "Host (ssh alias or user@host)"), ("port", "ssh port (optional)"),
              ("ssh_options", "Extra ssh options (optional)"), ("workdir", "Remote work directory"),
              ("scheduler", "Scheduler"), ("partition", "Default partition/queue"), ("account", "Default account"),
              ("qos", "QOS (Slurm, optional)"), ("modules", "Modules"), ("toolchain", "Build with"),
              ("setup", "Extra setup commands")]
    CHOICES = {"scheduler": ("auto", "slurm", "pbs", "direct"), "toolchain": ("auto", "modules", "conda", "bundle")}

    def __init__(self, app, on_change=None):
        super().__init__(app)
        self.title("Remote computers")
        self.app, self.on_change = app, on_change
        self.transient(app)
        left = ttk.Frame(self, padding=8)
        left.pack(side="left", fill="y")
        self.lb = tk.Listbox(left, width=22, height=14, exportselection=False)
        self.lb.pack(fill="y", expand=True)
        self.lb.bind("<<ListboxSelect>>", lambda e: self.load())
        ttk.Button(left, text="New", command=self.new).pack(fill="x", pady=(6, 0))
        ttk.Button(left, text="Remove", command=self.remove).pack(fill="x")
        right = ttk.Frame(self, padding=8)
        right.pack(side="left", fill="both", expand=True)
        self.name = tk.StringVar()
        ttk.Label(right, text="Name").grid(row=0, column=0, sticky="w")
        ttk.Entry(right, textvariable=self.name, width=40).grid(row=0, column=1, sticky="we", pady=2)
        self.vars = {}
        for i, (k, lab) in enumerate(self.FIELDS, start=1):
            ttk.Label(right, text=lab).grid(row=i, column=0, sticky="w")
            v = tk.StringVar()
            self.vars[k] = v
            if k in self.CHOICES:
                w = ttk.Combobox(right, textvariable=v, values=self.CHOICES[k], state="readonly", width=38)
            else:
                w = ttk.Entry(right, textvariable=v, width=40)
            w.grid(row=i, column=1, sticky="we", pady=2)
        right.columnconfigure(1, weight=1)
        hint = ("ssh must work without a password prompt (keys or an ssh agent; ~/.ssh/config aliases work). "
                "For sites with two-factor login, connect once in a Terminal: the connection is shared for "
                "10 minutes. Modules: 'auto' picks compiler, MPI, FFTW and HDF5 modules; or list them. "
                "Build with: 'auto' tries the cluster's modules, then a private conda-forge toolchain "
                "(needs internet on the cluster).")
        ttk.Label(right, text=hint, foreground="#666", wraplength=520, justify="left").grid(
            row=len(self.FIELDS) + 1, column=0, columnspan=2, sticky="w", pady=(6, 0))
        b = ttk.Frame(right)
        b.grid(row=len(self.FIELDS) + 2, column=0, columnspan=2, sticky="we", pady=(8, 0))
        ttk.Button(b, text="Save", command=self.save).pack(side="left")
        self.test_btn = ttk.Button(b, text="Save and test connection", command=self.test)
        self.test_btn.pack(side="left", padx=6)
        ttk.Button(b, text="Close", command=self.destroy).pack(side="right")
        self.info = tk.Text(right, height=9, width=70, wrap="word", background="#f6f6f6")
        self.info.grid(row=len(self.FIELDS) + 3, column=0, columnspan=2, sticky="nsew", pady=(8, 0))
        right.rowconfigure(len(self.FIELDS) + 3, weight=1)
        self.reload()
        if not R.profiles():
            self.new()

    def reload(self, select=None):
        self.lb.delete(0, "end")
        names = sorted(R.profiles())
        for n in names:
            self.lb.insert("end", n)
        if select in names:
            i = names.index(select)
            self.lb.selection_set(i)
            self.load()
        elif names:
            self.lb.selection_set(0)
            self.load()

    def load(self):
        sel = self.lb.curselection()
        if not sel:
            return
        name = self.lb.get(sel[0])
        p = R.get_profile(name)
        self.name.set(name)
        for k, v in self.vars.items():
            v.set(p.get(k, ""))

    def new(self):
        self.lb.selection_clear(0, "end")
        self.name.set("")
        for k, v in self.vars.items():
            v.set(R.PROFILE_DEFAULTS.get(k, ""))

    def save(self):
        name = self.name.get().strip()
        if not name or not self.vars["host"].get().strip():
            messagebox.showerror(APP, "A name and a host are required.", parent=self)
            return None
        try:
            R.save_profile(name, **{k: v.get().strip() for k, v in self.vars.items()})
        except R.RemoteError as e:
            messagebox.showerror(APP, str(e), parent=self)
            return None
        self.reload(select=name)
        if self.on_change:
            self.on_change()
        return name

    def remove(self):
        sel = self.lb.curselection()
        if sel and messagebox.askyesno(APP, "Forget the remote computer %s? Files on it are not touched."
                                       % self.lb.get(sel[0]), parent=self):
            R.delete_profile(self.lb.get(sel[0]))
            self.reload()
            if self.on_change:
                self.on_change()

    def test(self):
        name = self.save()
        if not name:
            return
        self.info.delete("1.0", "end")
        self.info.insert("end", "Connecting to %s…\n" % self.vars["host"].get())
        self.test_btn.configure(state="disabled")

        def done(info):
            self.test_btn.configure(state="normal")
            self.info.delete("1.0", "end")
            self.info.insert("end", R.describe(info))
            if info["scheduler"] == "direct":
                self.info.insert("end", "\n\nNo Slurm or PBS found: jobs will run directly on this machine.")
            if not info.get("modules") and not info["has_internet"]:
                self.info.insert("end", "\n\nNeither modules nor internet access: builds need a prebuilt bundle.")

        def fail(e):
            self.test_btn.configure(state="normal")
            self.info.delete("1.0", "end")
            self.info.insert("end", "Connection failed:\n%s" % e)

        run_bg(self, lambda: R.probe(R.get_profile(name)), done, fail)


class JobsWindow(tk.Toplevel):
    _instance = None

    @classmethod
    def open(cls, app):
        if cls._instance is not None and cls._instance.winfo_exists():
            cls._instance.lift()
            cls._instance.refresh_list()
            return cls._instance
        cls._instance = cls(app)
        return cls._instance

    def __init__(self, app):
        super().__init__(app)
        self.app = app
        self.title("Remote jobs")
        self.geometry("1000x520")
        cols = ("host", "state", "progress", "procs", "submitted")
        self.tree = ttk.Treeview(self, columns=cols, show="tree headings", height=10)
        self.tree.heading("#0", text="Job")
        self.tree.column("#0", width=300)
        for c, w in zip(cols, (140, 200, 130, 60, 170)):
            self.tree.heading(c, text=c.capitalize())
            self.tree.column(c, width=w, anchor="w")
        self.tree.pack(fill="both", expand=False, padx=8, pady=(8, 4))
        b = ttk.Frame(self, padding=(8, 0))
        b.pack(fill="x")
        for text, cmd in (("Refresh", self.refresh), ("Show log", self.show_log), ("Stop (checkpoint)", self.stop),
                          ("Cancel", self.cancel), ("Analyze (no download)", self.analyze), ("Fetch results…", self.fetch),
                          ("Resume", self.resume), ("Remove from list", self.forget)):
            ttk.Button(b, text=text, command=cmd).pack(side="left", padx=(0, 6))
        self.out = tk.Text(self, wrap="none", height=14, font=("Menlo" if os.uname().sysname == "Darwin" else "Monospace", 10),
                           background="#111", foreground="#e8e8e8")
        self.out.pack(fill="both", expand=True, padx=8, pady=8)
        self.refresh_list()
        self.refresh()
        self._auto()

    def _auto(self):
        if self.winfo_exists():
            if any(not j.get("state", "").startswith(FINAL_PREFIXES) for j in R.jobs()):
                self.refresh(quiet=True)
            self.after(60000, self._auto)

    def refresh_list(self):
        sel = self.selected(quiet=True)
        self.tree.delete(*self.tree.get_children())
        for j in reversed(R.jobs()):
            self.tree.insert("", "end", iid=j["id"], text=j["id"],
                             values=(j.get("host", ""), j.get("state", ""), j.get("progress", ""), j.get("nprocs", ""),
                                     j.get("submitted", "")[:19].replace("T", " ")))
        if sel and self.tree.exists(sel):
            self.tree.selection_set(sel)

    def selected(self, quiet=False):
        sel = self.tree.selection() if hasattr(self, "tree") else ()
        if not sel:
            if not quiet:
                messagebox.showinfo(APP, "Select a job first.", parent=self)
            return None
        return sel[0]

    def say(self, text):
        self.out.delete("1.0", "end")
        self.out.insert("end", text)
        self.out.see("end")

    def refresh(self, quiet=False):
        pending = [j["id"] for j in R.jobs() if not j.get("state", "").startswith(FINAL_PREFIXES)]
        if not pending:
            self.refresh_list()
            return

        def work():
            errs = []
            for jid in pending:
                try:
                    R.status(jid)
                except R.RemoteError as e:
                    errs.append("%s: %s" % (jid, e))
            return errs

        def done(errs):
            self.refresh_list()
            if errs and not quiet:
                self.say("\n".join(errs))

        run_bg(self, work, done, (lambda e: None) if quiet else None)

    def _job_action(self, label, fn, show=True):
        jid = self.selected()
        if not jid:
            return
        self.say("%s %s…" % (label, jid))
        run_bg(self, lambda: fn(jid), lambda r: (self.say(str(r)) if show else None, self.refresh_list()))

    def show_log(self):
        self._job_action("Reading the log of", lambda jid: R.log_tail(jid, 200))

    def stop(self):
        self._job_action("Asking to stop", R.stop)

    def cancel(self):
        jid = self.selected()
        if jid and messagebox.askyesno(APP, "Cancel %s now? Without a checkpoint the run cannot be resumed."
                                       % jid, parent=self):
            self._job_action("Cancelling", R.cancel)

    def analyze(self):
        """Plot and summarize the job's output on the Results tab; the remote computer reduces it."""
        jid = self.selected()
        if jid:
            self.app.analyze_job(jid)

    def fetch(self):
        jid = self.selected()
        if not jid:
            return
        job = R.get_job(jid)
        default = os.path.join(os.path.dirname(job["par"]), "remote-results")
        dest_parent = filedialog.askdirectory(parent=self, title="Folder to download the results into",
                                              initialdir=default if os.path.isdir(default) else os.path.dirname(job["par"]))
        if not dest_parent:
            return
        dest = os.path.join(dest_parent, jid)
        self.say("Downloading %s into %s (checkpoints are left on the remote computer)…" % (jid, dest))
        run_bg(self, lambda: R.fetch(jid, dest, log=lambda m: None),
               lambda d: (self.say("Downloaded to %s" % d), self.app.remote_fetched(job, d)))

    def resume(self):
        jid = self.selected()
        if jid and messagebox.askyesno(APP, "Start a new job that continues %s from its last checkpoint?" % jid,
                                       parent=self):
            self.say("Submitting a continuation of %s…" % jid)
            run_bg(self, lambda: R.resume(jid, log=lambda m: None),
                   lambda j: (self.say("Submitted %s" % j["id"]), self.refresh_list()))

    def forget(self):
        jid = self.selected()
        if jid and messagebox.askyesno(APP, "Remove %s from this list? Nothing on the remote computer is deleted."
                                       % jid, parent=self):
            R._save(R.JOBS_FILE, [j for j in R.jobs() if j["id"] != jid])
            self.refresh_list()
