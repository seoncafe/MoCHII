#!/bin/bash
# Stromgren sphere with a physical-unit stellar spectrum (L_lambda vs lambda);
# the ionizing luminosity is derived from the file, not set in the namelist.
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
python3 make_physical_spectrum.py
mpirun -np 1 ../../MoCHII.x physical_spectrum.in
