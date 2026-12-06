#!/usr/bin/env python3
"""Write the one-clump tables read by zone_n*.in (clump_input_file).

The resolved runs (car_n*.in) put n_H = nH_const in every cell of the
112^3 'car' grid on [-0.42, 0.42]^3 pc whose center lies within
rmax = 0.1 pc of the origin (the leaf-center rule of grid_mod_amr), so the
gas volume is a staircase sphere.  The single clump is given the radius of
the sphere of the same volume, so the two runs hold the same mass of gas at
the same density; the script prints both radii.

Each table has one row (columns X, Y, Z, R_CLUMP, NH; HDF5 group CLUMPS)
with the keywords N_CLUMPS and DIST_CM, which MoCHII checks.

    python3 make_clump_table.py
"""
import os

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PC_CM = 3.0856775814913673e18      # cm in one pc (the code's 'pc')
NX = 112                           # car grid of car_n*.in
XMAX = 0.42                        # half box [pc]
RMAX = 0.1                         # sphere radius of car_n*.in [pc]
DENSITIES = (10, 100, 1000, 1500, 2000, 3000, 10000)   # n_H [cm^-3]


def staircase_radius():
    """Radius of the sphere with the volume of the car cells inside RMAX."""
    dx = 2.0 * XMAX / NX
    c = -XMAX + dx * (np.arange(NX) + 0.5)
    x, y, z = np.meshgrid(c, c, c, indexing="ij")
    ncell = np.count_nonzero(np.sqrt(x**2 + y**2 + z**2) <= RMAX)
    vol = ncell * dx**3
    return (3.0 * vol / (4.0 * np.pi))**(1.0 / 3.0), ncell


def main():
    r_eq, ncell = staircase_radius()
    print(f"car grid: {ncell} gas cells, volume-equivalent radius "
          f"{r_eq:.8f} pc (rmax = {RMAX} pc)")
    for nh in DENSITIES:
        name = os.path.join(HERE, f"clump_n{nh:05d}.h5")
        with h5py.File(name, "w") as f:
            g = f.create_group("CLUMPS")
            for col, val in (("X", 0.0), ("Y", 0.0), ("Z", 0.0),
                             ("R_CLUMP", r_eq), ("NH", float(nh))):
                g.create_dataset(col, data=np.array([val], dtype=np.float64))
            g.attrs["N_CLUMPS"] = np.int64(1)
            g.attrs["DIST_CM"] = PC_CM
        print("wrote", name)


if __name__ == "__main__":
    main()
