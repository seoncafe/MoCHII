#!/usr/bin/env python3
"""Write shadow_clumps.h5, the three-clump table of the shadow example.

Columns X, Y, Z, R_CLUMP [pc, the code length of the inputs] and NH
[cm^-3] in a group CLUMPS, the five required columns of clump_input_file
(User Guide, Section "The clump table"); the keywords N_CLUMPS and DIST_CM
are checked by the code when present.

  F (front)   (0, 0, 1.0),  r = 0.20, n_H = 1e4: blocks the star; its cone
              of directions has half-angle arcsin(0.20/1.0) = 11.54 deg.
  S (shadow)  (0, 0, 2.0),  r = 0.25, n_H = 100: seen from the star it
              subtends arcsin(0.25/2.0) = 7.18 deg about the same axis, so
              it lies wholly in the shadow of F (every ray from the star
              to S crosses at least 0.31 pc of F).
  C (control) (2 sin 30, 0, 2 cos 30), r = 0.25, n_H = 100: the same
              distance and clump as S, 30 deg off the axis, outside the
              shadow (30 - 7.18 > 11.54 deg); directly photoionized, it is
              also the main source of the recombination photons that reach S.

    python3 make_clump_table.py
"""
import os

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PC_CM = 3.0856775814913673e18      # IAU 2015 pc [cm], DIST_CM of 'pc'

PHI = np.radians(30.0)
CLUMPS = {   # name: (x, y, z, r_clump, n_H)
    "F": (0.0, 0.0, 1.0, 0.20, 1.0e4),
    "S": (0.0, 0.0, 2.0, 0.25, 1.0e2),
    "C": (2.0 * np.sin(PHI), 0.0, 2.0 * np.cos(PHI), 0.25, 1.0e2),
}
NAMES = list(CLUMPS)


def check_shadow():
    """S wholly inside the cone of F, C wholly outside it, no overlaps."""
    x = {k: np.array(v[:3]) for k, v in CLUMPS.items()}
    r = {k: v[3] for k, v in CLUMPS.items()}
    half = {k: np.arcsin(r[k] / np.linalg.norm(x[k])) for k in CLUMPS}
    ang = {k: np.arccos(x[k] @ x["F"] / np.linalg.norm(x[k])
                        / np.linalg.norm(x["F"])) for k in CLUMPS}
    assert ang["S"] + half["S"] < half["F"], "S is not wholly shadowed"
    assert ang["C"] - half["C"] > half["F"], "C is partly shadowed"
    for i, a in enumerate(NAMES):
        for b in NAMES[i + 1:]:
            assert np.linalg.norm(x[a] - x[b]) > r[a] + r[b], (a, b)


def main():
    check_shadow()
    cols = np.array([CLUMPS[k] for k in NAMES], dtype=np.float64).T
    path = os.path.join(HERE, "shadow_clumps.h5")
    with h5py.File(path, "w") as f:
        g = f.create_group("CLUMPS")
        for name, col in zip(("X", "Y", "Z", "R_CLUMP", "NH"), cols):
            g.create_dataset(name, data=col)
        g.attrs["N_CLUMPS"] = np.int32(len(NAMES))
        g.attrs["DIST_CM"] = PC_CM
    print("wrote", path, "rows", NAMES)


if __name__ == "__main__":
    main()
