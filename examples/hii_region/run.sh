#!/bin/bash
# H II region with metal cooling, self-consistent Te, and emission lines
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x hii_region.in
