# MoCHII versions

Each version adds the capability described below to the one before it. The
atomic data and the gas and dust physics are the same in all three.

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
