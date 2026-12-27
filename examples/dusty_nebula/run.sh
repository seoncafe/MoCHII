#!/bin/bash
# Dusty photoionized sphere with EUV dust absorption, scattering, and IR emission
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x dusty_nebula.in
