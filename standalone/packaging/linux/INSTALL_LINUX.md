# SpecCosmo on Linux

SpecCosmo is built from source on your machine with the distribution's own compilers, Open MPI,
FFTW and HDF5, so it runs at native speed on any CPU.

## Install

```sh
tar xzf SpecCosmo-<version>-Linux.tar.gz
cd SpecCosmo-<version>-Linux
./install_linux.sh
```

The installer:
- checks the archive against `SHA256SUMS.txt`;
- installs the packages it needs, with `sudo` (on Debian without sudo it says how to do this
  step as root):
  - Ubuntu and Debian: `apt-get`
  - Fedora: `dnf`
  - RHEL, Rocky and Alma: `dnf`, after you enable EPEL and CRB;
- builds SpecCosmo, which takes 5–15 minutes;
- runs a two-iteration test;
- adds the `speccosmo` and `speccosmo-gui` commands in `~/.local/bin` and a **SpecCosmo** entry in
  the applications menu.

The log of every run is in `~/speccosmo-install-log.txt`. `./setup.sh diag` prints the
machine state for a support request.

**Without sudo** (a cluster login node, for example): make a C/C++/Fortran compiler, CMake,
Open MPI, FFTW3 with MPI, HDF5 and python3 with Tk available, for example with `module load`.
Then run `./install_linux.sh --no-deps`. This is also the route on distributions without
`apt-get` or `dnf` (Arch, openSUSE). Other compilers work if you set `CC`, `CXX` and `FC`. If
`mpirun` is not allowed on a login node, the test run is reported as a warning only.

To run on a cluster from your own computer, you don't need this installer. The **Run on a remote
computer** section of the GUI's Run tab builds SpecCosmo on the cluster and submits jobs there.

## Use

- **GUI:** SpecCosmo in the applications menu, or `speccosmo-gui`.
- **Command line:** open a new terminal, then:

  ```sh
  cd ~/speccosmo-runs
  cp ~/speccosmo/src/standalone/examples/par/Biermann_VIZ_32_GRc.par run.par
  mpirun -np 4 speccosmo run.par
  ```

  The installer puts `~/.local/bin` on the PATH in `~/.bashrc`, and in `~/.zshrc` for zsh. For
  fish, run `fish_add_path ~/.local/bin` once. After a `--no-deps` install, load the same modules
  before running.
- **If the GUI does not open:** its messages are in `~/.speccosmo-gui.log`.

## Update and removal

- **Update:** run the installer from a newer bundle. It replaces the source and the build, and
  leaves `~/speccosmo-runs` alone. If the new build fails, the previous install is put back.
- **Removal:**
  ```sh
  rm -rf ~/speccosmo ~/.local/bin/speccosmo ~/.local/bin/speccosmo-gui ~/.local/bin/speccosmo-gui-menu \
         ~/.local/share/applications/speccosmo.desktop ~/.speccosmo-gui.log ~/speccosmo-install-log.txt
  ```
  Then delete the `export PATH=...` lines the installer added at the end of `~/.bashrc` (and
  `~/.zshrc`). `~/speccosmo-runs` holds your runs; keep or delete it as you like.

## Making the bundle (developers)

```sh
standalone/packaging/linux/make_linux_bundle.sh [REV] [OUTDIR]
```
