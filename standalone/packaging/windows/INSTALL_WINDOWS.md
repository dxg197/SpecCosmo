# SpecCosmo on Windows

SpecCosmo runs on Windows inside **WSL2**, Microsoft's built-in Linux environment, with Ubuntu 24.04.
It is built there from source using Ubuntu's own compilers, Open MPI, FFTW and HDF5, which is the same build
that runs on Linux machines and clusters, and it runs at native speed. The GUI opens as an ordinary
window through WSLg.

## Install

1. Unzip `SpecCosmo-<version>-Windows.zip` and keep its files together.
2. Double-click **`Install-SpecCosmo.cmd`** and accept the administrator prompt.

On a PC without WSL the installer enables it and asks you to restart. After the restart, Ubuntu
asks for a Linux user name and password the first time it starts. Double-click the installer again
after each of these steps; it continues where it stopped.

The installer then:
- checks the archive against `SHA256SUMS.txt`;
- installs the Ubuntu packages;
- builds SpecCosmo, which takes 5–15 minutes;
- runs a two-iteration test;
- adds a **SpecCosmo** shortcut to the Start Menu and the Desktop.

A transcript of every run is written to `%USERPROFILE%\speccosmo-install-log.txt`. If the
installer stops with an error, that file is the one to send back. Running
`install_windows.ps1 -Diagnose` collects the same information without installing anything.

## Requirements

- Windows 10 build 19041 or later, or Windows 11, on x86_64 or Arm.
- Virtualization enabled in the BIOS/UEFI (Intel VT-x / AMD-V).
- About 3 GB of disk space.
- For the GUI on Windows 10: WSLg, which comes with the current WSL (`wsl --update`). The command
  line works without it.

## Use

- **GUI:** the SpecCosmo shortcut.
- **Command line:** open Ubuntu (or run `wsl`), then:

  ```sh
  cd ~/speccosmo-runs
  mpirun -np 4 speccosmo run.par
  ```

Keep parameter files and output in the Linux home directory (`~/speccosmo-runs`), not on `C:`.
Writing through `/mnt/c` is about ten times slower. In Windows Explorer the Linux files are under
`\\wsl.localhost\Ubuntu-24.04\home\<user>`.

By default WSL2 gives Linux half of the PC's memory. For large grids, raise the limit:
1. Add the lines below to `%USERPROFILE%\.wslconfig`.
2. Run `wsl --shutdown`.

```
[wsl2]
memory=24GB
```

## Update and removal

- **Update:** run the installer from a newer bundle. It replaces the source and the build, and
  leaves `~/speccosmo-runs` alone.
- **Removal:** delete the shortcuts and the folder `%LOCALAPPDATA%\SpecCosmo`. Then, in Ubuntu,
  run `rm -rf ~/speccosmo ~/.local/bin/speccosmo ~/.local/bin/speccosmo-gui`.

## Making the bundle (developers)

```sh
standalone/packaging/windows/make_windows_bundle.sh [REV] [OUTDIR]
```

This writes `SpecCosmo-<version>-Windows.zip`, which contains:
- the installer files;
- `git archive` of REV as `speccosmo-<version>-src.tar.gz`;
- `SHA256SUMS.txt`.

`wsl_setup.sh` (the Linux half) can be tested on any Ubuntu machine:

```sh
sudo ./wsl_setup.sh deps
./wsl_setup.sh build speccosmo-<version>-src.tar.gz
./wsl_setup.sh check
```
