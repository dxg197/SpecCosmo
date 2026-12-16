FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update -q && apt-get install -y -q --no-install-recommends \
      openssh-server slurm-wlm munge curl bzip2 ca-certificates python3 \
      build-essential gfortran cmake openmpi-bin libopenmpi-dev libfftw3-dev libfftw3-mpi-dev libhdf5-dev \
    && rm -rf /var/lib/apt/lists/*
RUN useradd -m -s /bin/bash sc && mkdir -p /home/sc/.ssh /run/sshd /var/spool/slurmctld /var/spool/slurmd /var/log/slurm \
    && chown slurm:slurm /var/spool/slurmctld /var/spool/slurmd /var/log/slurm
COPY key.pub /home/sc/.ssh/authorized_keys
RUN chown -R sc:sc /home/sc/.ssh && chmod 700 /home/sc/.ssh && chmod 600 /home/sc/.ssh/authorized_keys
COPY slurm.conf /etc/slurm/slurm.conf
COPY cgroup.conf /etc/slurm/cgroup.conf
COPY start.sh /start.sh
EXPOSE 22
CMD ["bash", "/start.sh"]
