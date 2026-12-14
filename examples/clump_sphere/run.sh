#!/bin/bash
# Clump medium: a central star ionizes 300 dense spherical clumps in vacuum
# (H, He, C, N, O, Ne, S, dust, solve_te).  The first run generates the
# population and writes it to clump_sphere_clumps.h5; the second reads that
# table back and replaces the dust law by laursen09_live; clump_table_sed and
# clump_sphere_sed are the laursen09_live and global_dgr runs with the SEDust
# stochastic dust emission.  Then the figure.
# set -e: a failed run stops the script, so the table run and the figure
# never use the outputs of an earlier run.
set -e
mpirun -np 8 ../../MoCHII.x clump_sphere.in
mpirun -np 8 ../../MoCHII.x clump_table.in
mpirun -np 8 ../../MoCHII.x clump_table_sed.in
mpirun -np 8 ../../MoCHII.x clump_sphere_sed.in
python3 plot_clump_sphere.py
