#!/bin/bash
# mpirun of the tests run by build-cpu.slurm and build-tests.slurm on a
# login node, outside of a job: cray-mpich is launched by srun only, which
# is not available there; the program is run alone (one process, singleton
# initialisation of MPI), whatever the number of processes asked for. The
# tests which compare a parallel computation to the sequential one are then
# sequential computations.
#
# usage: mpirun [-n <processes>] [--map-by ...] <program> [arguments...]
while [ $# -gt 0 ]; do
  case "$1" in
    -n | -np | --np | -c | --map-by | --bind-to) shift 2 ;;
    -*) shift ;;
    *) break ;;
  esac
done
exec "$@"
