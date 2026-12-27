#!/bin/bash
# Two stars of different temperature and luminosity: overlapping H II regions.
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x multiple_sources.in
