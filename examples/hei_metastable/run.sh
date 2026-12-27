#!/bin/bash
# He I 2^3S metastable diagnostic (par%hei_metastable): the 2^3S population
# n_3, the 10833 A absorption opacity, and the 2^3S photoionization rate Phi_3.
# The switch adds only the diagnostic output; the physics is unchanged.
#   low density   -> radiative limit (n_3/n_HeII ~ alpha_3 n_e/A_31)
#   high density  -> collisional plateau (n_e > n_crit suppresses n_3)
#   low + FUV     -> soft-UV Phi_3 depletes n_3 near the star
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mpirun -np 1 ../../MoCHII.x hei_low_density.in
mpirun -np 1 ../../MoCHII.x hei_high_density.in
mpirun -np 1 ../../MoCHII.x hei_low_density_fuv.in
