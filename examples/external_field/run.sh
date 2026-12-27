#!/bin/bash
# Cloud in an isotropic external ionizing field, with peel-off silhouette imaging.
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x external_field.in
