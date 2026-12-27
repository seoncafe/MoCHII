#!/bin/bash
# Neutral cloud in the standard interstellar radiation field (Draine ISRF
# preset): FUV penetrates and photoionizes C/Mg in a skin, dust stops it inside.
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x isrf_cloud.in
