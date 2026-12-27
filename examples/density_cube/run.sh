#!/bin/bash
# 3D FITS density cube read directly onto a Cartesian grid
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x density_cube.in
