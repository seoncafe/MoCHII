#!/bin/bash
# Peel-off imaging of direct and dust-scattered light toward an observer
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x peeloff_imaging.in
