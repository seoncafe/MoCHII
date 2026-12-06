# examples

Run templates, following the MoCafe examples/ pattern (one directory per case
with an input namelist + `run.sh`). Each `run.sh` launches the case with
`mpirun -np 8 ../../MoCHII.x <name>.in`; outputs are written next to the input
with the `out_file` basename.

Most cases build a uniform-density sphere or shell directly from the namelist
(`grid_type='car'` with `nx/ny/nz`, `xmax/ymax/zmax`, `nH_const`, and `rmax` or
`rmin`+`rmax`), so no grid file is needed; `clump_sphere` generates its clump
population from the namelist. The cases that read a grid or density
file keep that file in their own directory.

| Example | What it demonstrates |
|---|---|
| `stromgren_sphere` | Classic Stromgren sphere: H + He photoionization equilibrium around a central hot star, at fixed electron temperature. `stromgren_reemission.in` runs the same sphere with the diffuse field re-emitted at the point of absorption (`par%diffuse_launch='absorption_reemission'`) instead of launched from the emitting cells. |
| `stellar_spectrum` | Photoionization driven by a young stellar-population SED (`par%ion_spectrum`) instead of a blackbody; `make_spectrum.py` converts a 10 Myr FSPS population, which is soft (its hot stars have died) and barely ionizes helium. |
| `physical_spectrum` | Stellar spectrum in PHYSICAL units (`par%spectrum_type='per_ang'`, L_lambda vs lambda): the ionizing luminosity is derived from the file, not set with `par%luminosity`, and printed in the log; `make_physical_spectrum.py` writes a 4e4 K blackbody normalized to the `stromgren_sphere` luminosity, so the ionization structure matches that example. |
| `hii_region` | H II region with metal cooling, a self-consistent electron temperature, and emission-line + nebular-continuum output. |
| `dusty_nebula` | Dusty photoionized sphere: grains absorb and forward-scatter in the ionizing band, and grain heating sets an equilibrium dust temperature with an infrared spectrum. |
| `pdr` | Photodissociation region: the FUV band drives grain photoelectric heating while metal electrons and metal-line cooling set the temperature beyond the ionization front. |
| `cosmological_cutout` | Illustris-TNG density cutout ionized by a source at the density peak, with the octree re-refined on the ionization front. |
| `adaptive_refinement` | Solution-driven octree re-refinement of the ionization front, resolving the front on a coarse base grid. |
| `peeloff_imaging` | Peel-off imaging: direct and dust-scattered light in the ionizing and FUV bands projected onto an image plane toward an observer. |
| `density_cube` | A 3D FITS density cube read directly onto a Cartesian grid (`make_cube.py` builds a clumpy cube). |
| `external_field` | A cloud in an isotropic external ionizing field (`par%ext_intensity`, no internal star): the field ionizes a skin around a neutral core, and the peel-off image shows the core in silhouette against the background (`direc0/direct` = the line-of-sight `e^tau` map). |
| `isrf_cloud` | A dense neutral cloud bathed in the standard interstellar radiation field (an ISRF preset, `par%ext_spectrum='draine'`, FUV-only, requires `add_fuv`): the FUV field carries no ionizing photons but photoionizes low-threshold carbon and magnesium in a dust-attenuated skin, leaving a C II skin over a C I-dominated core (`par%metal_ne` supplies the electrons that let carbon recombine). |
| `multiple_sources` | Two stars of different temperature and luminosity in one uniform medium (`par%nsource=2`, `src_lum`/`src_tstar`): overlapping H II regions of different size, with an He III core and a larger He II zone around the hotter star; `make_two_spectra.py` writes the tabulated multi-column spectrum alternative (`par%src_spectrum_file`). |
| `hei_metastable` | He I 2^3S metastable diagnostic (`par%hei_metastable`): the 2^3S population, the 10833 A line-center absorption opacity, and the 2^3S photoionization rate. Three runs contrast the low-density radiative limit, the high-density collisional plateau, and soft-UV (`add_fuv`) depletion of the metastable reservoir near the star. `par%hei_metastable` writes the population; it also feeds back into the ionization balance, the thermal balance and the He I recombination photons through `par%hei_metastable_coupling` (on by default; set explicitly in these examples), and the band extends to the 4.78 eV 2^3S edge unless the input sets `add_fuv` itself (`hei_low_density` turns it off for the contrast). |
| `clump_sphere` | Clump medium (`par%grid_type='clump'`): a central star ionizes 300 dense spherical clumps in vacuum (H, He, five metals, dust, `solve_te`). `clump_sphere.in` generates the population and writes it with `save_clump_info`; `clump_table.in` reads that table back (`clump_input_file`) with the ionization-dependent dust law `laursen09_live`. `plot_clump_sphere.py` plots x_HII and T_e of each clump against its distance from the star, colored by `Tau_LyEdge`. |
| `clump_escape` | Lyman-continuum escape through opaque clumps (picket fence): f_cov = 0.3, 1, 3 and one dusty case. The stellar escape fraction from the LEDGER (0.740, 0.326, 0.019) equals the uncovered sky fraction of the realized placement; at f_cov = 3 it is 0.43 of e^-f_cov because the non-overlapping placement covers the sky more evenly. The diffuse escape stays below 6e-6. |
| `clump_shadow` | A clump in the shadow of an opaque clump (two-clump table; `transported` vs `on_the_spot`): only the transported recombination continuum ionizes it (x_HII = 0.043, neutral on the spot), within 1.2% of an estimate from the neighbors' recombination emission; 2^21 packets give a scatter of 0.24% between Sobol scrambles. |
| `clump_bipolar` | 400 clumps in a 40-degree bicone (`cone_opening`) against the isotropic placement: pole and equator peel-off images, an H-beta map projected from the clump emissivities, and the stellar transmission in 162 directions, which matches the uncovered sky of the realized placement (escape 0.826 vs 0.685). |
| `clump_external` | 1067 clumps lit by an isotropic external field (`ext_geometry='sph'`, no star): outer clumps shadow inner ones, so x_HII follows the transmission T computed from the realized placement (correlation 0.990), and the external photoionizations agree with a ray-traced estimate to 0.06%. |
| `clump_filling_factor` | Stromgren sphere in small photoionized clumps of filling factor 0.30-0.01 (n_H = 1000, H + He, fixed T_e) against the smooth sphere: the ionized radius follows epsilon^(-1/3) to 0.7% for epsilon >= 0.03 (3% short at 0.01, where the front widens and photons leak), and L(H-beta) stays independent of epsilon to 1.6%. A metal + `solve_te` pair recovers epsilon from the [O II] density against the H-beta rms density (Osterbrock & Flather 1959); [S II] overestimates it by about 2. |
| `clump_single_zone` | One clump read from `clump_input_file` as a single zone against the same sphere resolved on a 112^3 Cartesian grid, n_H = 10-1e4 (Tau_LyEdge 1e-4 to 3e4), hydrogen-only and metal sets: the single zone is exact to the Monte Carlo noise while Tau_LyEdge <= 3, and overestimates x_HII by up to 0.24 once the ionization front lies inside the clump. |
