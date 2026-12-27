#!/bin/bash
# Stromgren sphere: H/He photoionization equilibrium.
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x stromgren_sphere.in
# the same sphere with the diffuse field re-emitted at the absorption point
mpirun -np 1 ../../MoCHII.x stromgren_reemission.in
