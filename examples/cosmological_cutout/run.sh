#!/bin/bash
# Illustris-TNG density cutout ionized with I-front re-refinement
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x cosmological_cutout.in
