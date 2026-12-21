#!/bin/bash
mkdir -p /run/munge && chown munge:munge /run/munge
[ -f /etc/munge/munge.key ] || (mungekey -c 2>/dev/null || dd if=/dev/urandom of=/etc/munge/munge.key bs=1024 count=1) 
chown munge:munge /etc/munge/munge.key; chmod 400 /etc/munge/munge.key
su -s /bin/bash munge -c munged
mkdir -p /sys/fs/cgroup/system.slice; slurmctld; slurmd
exec /usr/sbin/sshd -D -e
