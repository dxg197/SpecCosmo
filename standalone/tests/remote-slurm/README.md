# Test cluster for remote runs

A disposable single-node Slurm "cluster" in a container (Ubuntu 24.04 with sshd, Slurm, Open MPI,
FFTW and HDF5), for testing `speccosmo_remote.py` and the GUI's remote panel without a real
cluster. Works with Docker or with Colima on a Mac.

```sh
cd standalone/tests/remote-slurm
ssh-keygen -q -t ed25519 -N "" -C speccosmo-test -f key          # test key, used only for this container
docker build -t speccosmo-sctest .
docker run -d --name sctest --hostname scnode --privileged --cgroupns=private \
       -p 127.0.0.1:2222:22 speccosmo-sctest
docker exec sctest sinfo                                          # node should be "idle"

# register it, using a separate config directory so your real remotes are untouched
export SPECCOSMO_CONFIG_DIR=/tmp/speccosmo-test-config
../../gui/speccosmo_remote.py add test sc@127.0.0.1 --port 2222 --modules none \
    "--ssh-options=-i $PWD/key -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile=/tmp/speccosmo-test-known_hosts"
../../gui/speccosmo_remote.py probe test
../../gui/speccosmo_remote.py submit test my.par --nprocs 2 --walltime 00:30:00
```

Notes:

* `slurm.conf` declares 4 CPUs and 3 GB of memory (a default Colima VM); adjust `NodeName` for
  a larger machine.
* Slurm's cgroup plugin needs `--privileged --cgroupns=private`; `start.sh` creates the cgroup
  directory `slurmd` expects.
* `--modules none` builds with the container's system packages. To test the conda-forge
  toolchain instead, use `--toolchain conda` (needs internet access from the container).
* Remove it with `docker rm -f sctest`; the key files are only for this container.
