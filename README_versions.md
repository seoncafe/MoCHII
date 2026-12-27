# MoCHII versions

Each version adds the capability described below to the one before it. The
atomic data and the gas and dust physics are the same in all four.

## v1.00

The base version: Monte Carlo photoionization and radiative transfer for
dusty photoionized nebulae on an adaptive octree (AMR) grid or a uniform
Cartesian grid.

- Ionization and thermal balance of H, He and the metals in every cell, with
  dust absorption, scattering, heating and thermal emission.
- Diffuse recombination radiation either absorbed on the spot or transported.
  When transported, every pass launches the diffuse emission of every cell as
  separate packets, distributed uniformly inside the cell.

## v1.10

Adds a second way to emit the transported diffuse field, selected with
`diffuse_launch = 'absorption_reemission'`.

- A packet absorbed by H I, He I or He II is not terminated. It continues
  from the point of absorption as a diffuse packet of the recombination
  continuum of the ion it produced, with a new isotropic direction and a
  weight scaled by the energy that one recombination returns to the
  ionizing band.
- The diffuse field is therefore emitted where the ionizing radiation is
  absorbed, instead of uniformly over the volume of a cell. The part of the
  recombination emission that the absorptions of the previous pass do not
  account for, and the emission that is not tied to an H or He absorption,
  are still launched from the cells as in v1.00.
- The default (`diffuse_launch = 'leaf_emissivity'`) is the v1.00 method.

## v1.20

Adds a clump medium, selected with `grid_type = 'clump'`.

- The medium is a sphere filled with non-overlapping spherical clumps; the
  space between the clumps is empty.
- Each clump is one uniform zone with its own density, temperature,
  ionization state, metal ionization stages, dust content and dust
  temperature, and clumps differ from one another as cells do. Elemental
  abundances are the same everywhere.
- All the physics of the cell grids acts in a clump: photoionization, heating
  and cooling, dust heating, scattering and emission, and the transported
  diffuse field of either launch method.
- The clump population is generated from a requested number, volume filling
  factor or covering factor, with radial laws for the clump radius, the gas
  density and the number density of clumps and an optional bicone, or it is
  read from a table.
- Every dust density law of the cell grids is available, including the two
  metallicity- and ionization-dependent laws of Laursen et al. (2009).
- Packets travel from clump to clump by ray-sphere intersection, with a
  search grid that limits the clumps tested along a ray.
- Limitation: a clump is a single zone, so the ionization structure inside
  an optically thick clump is not resolved. The output lists the H I optical
  depth of each clump at the Lyman edge to identify such clumps.

## v1.30

Meant for large grids (up to 1024^3 cells). It has the capabilities of v1.20
and stores less for each cell; more of that is planned. v1.00,
v1.10 and v1.20 are not reduced further.

- Hybrid parallel version: MPI between nodes and OpenMP threads within a node.
  One process on a node, with a thread for each core, holds one copy of every
  array over the cells. v1.00, v1.10 and v1.20 use MPI alone, with one process
  for each core.
- Started from v1.20 on 2026-12-22. Done so far: the MPI-3 shared memory is
  removed, every process holds the grid in ordinary memory, and OpenMP
  threads divide both the calculations that go cell by cell (gas solves, metal
  stages, diffuse emission, dust temperature, continuum, lines and the SEDust
  emission spectrum) and the packets of the photon transport, which add to one
  copy of the sums under a lock of the cell. Each further process on a node
  adds another copy of the grid.
  The path sums of a pass become the rates in the same array, and the local
  584 A absorption is computed again instead of stored: with five metals at
  256^3 the largest memory in a pass fell from 31.1 to 14.7 GiB, with H+He at
  512^3 from 29.1 to 18.2 GiB.
- Each metal keeps only the stages the run can reach, found from `eion_max`,
  the highest temperature and the requested lines (54.4 eV, CHIANTI
  data, at most 4e4 K and the default lines: C IV, N IV, O III, Ne III, S V). Output arrays of the fractions have as
  many rows. The stage fractions are kept in real32. With five metals at 256^3
  and 54.4 eV the largest memory in a pass fell from 14.7 to 7.4 GiB.
- Output files are written, and a restart file is read, in parts: the largest
  memory of a whole run of that case fell from 9.4 to 7.8 GiB. Use HDF5
  (the default) for large grids; a `.fits.gz` file is held whole in memory.
- All threads compress and expand the HDF5 arrays over the leaves, which are
  stored with 24 significant bits (`round_output = F` for all bits; this storage
  is in all four versions). At 1024^3 with H+He the rates file fell from 84 to
  40 GB, and writing it from 60 to 8 minutes.
- The metal cooling by hydrogen impact is read from a table made at the start.
- The gas solve takes fewer steps to the same solution (secant steps in the
  electron density, metal stage fractions without logarithms, net exchange sums
  in hydrogen's balance): 57-77 s fell to 17-28 s for one iteration at 128^3 with
  five metals on 72 threads. Storing the logarithms and slopes of the
  charge-exchange and cooling tables halved it again, from 226 to 109 s in the
  first iteration at 256^3 (all four versions do so; the others gain about 10%). The metal
  lines come from a table of level populations when the cells outnumber its
  points: from 118-169 s to about 1 s for that case.
