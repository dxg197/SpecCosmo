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
- installs the packages it needs, with `sudo`:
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
Then run `./install_linux.sh --no-deps`.

To run on a cluster from your own computer, you don't need this installer. The **Run on a remote
computer** section of the GUI's Run tab builds SpecCosmo on the cluster and submits jobs there.

## Use

- **GUI:** SpecCosmo in the applications menu, or `speccosmo-gui`.
- **Command line:** open a new terminal, then:

  ```sh
  cd ~/speccosmo-runs
  mpirun -np 4 speccosmo run.par
  ```

## Update and removal

- **Update:** run the installer from a newer bundle. It replaces the source and the build, and
  leaves `~/speccosmo-runs` alone.
- **Removal:**
  ```sh
  rm -rf ~/speccosmo ~/.local/bin/speccosmo ~/.local/bin/speccosmo-gui ~/.local/share/applications/speccosmo.desktop
  ```

## Making the bundle (developers)

```sh
standalone/packaging/linux/make_linux_bundle.sh [REV] [OUTDIR]
```
