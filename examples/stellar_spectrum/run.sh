#!/bin/bash
# Photoionization by a young stellar-population SED (par%ion_spectrum).
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
python3 make_spectrum.py            # spec_young_fsps.dat -> fsps_young_eV.dat
mpirun -np 1 ../../MoCHII.x stellar_spectrum.in
