# clump_single_zone

How good is one uniform zone for a clump?  In a clump medium
(`grid_type = 'clump'`) every clump carries a single state: one set of
ionization fractions and one T_e, computed from the volume average of its
photoionization and heating rates.  Here one clump, read from a table
(`clump_input_file`), is compared with the same sphere of gas resolved on a
Cartesian grid, at seven densities from fully ionized to an ionization
front deep inside the clump.  The abscissa of the comparison is the
quantity the code writes for every clump, `Tau_LyEdge` = 2 r n_H x_HI
sigma_HI(13.598 eV) on the single state.

## Runs

`make_clump_table.py` writes `clump_n<n>.h5` (HDF5 group `CLUMPS`, columns
X, Y, Z, R_CLUMP, NH, keywords N_CLUMPS and DIST_CM; the layout of the
UserGuide, Section "The clump table").  For each n_H in 10, 100, 1000, 1500,
2000, 3000, 10000 cm^-3:

* `zone_n<n>.in`: `grid_type = 'clump'`, `rmax = 0.45` pc, the one clump of
  the table at the origin;
* `car_n<n>.in`: `grid_type = 'car'`, 112^3 cells on [-0.42, 0.42]^3 pc,
  `nH_const = n` in the cells whose centers lie within `rmax = 0.1` pc of the
  origin (9952 cells, cell width 0.0075 pc, 26.7 cells across the diameter),
  vacuum elsewhere.

Two sets of these pairs: `hzone_n<n>.in` / `hcar_n<n>.in` with hydrogen
only (`abund_He = 0`) at a fixed T_e = 1e4 K, where the only physics is the
hydrogen ionization balance and the transfer; and `zone_n<n>.in` /
`car_n<n>.in` with He, C, N, O, Ne, S and the thermal balance.  A last run,
`car_n00010_2p23.in`, repeats `car_n00010.in` with 2^23 packets.

### Conditions matched between the two runs

| item | single zone (`zone_n*.in`) | resolved (`car_n*.in`) |
|---|---|---|
| source | point, (0, 0, -0.4) pc | the same |
| spectrum and Q | 4e4 K blackbody, 3.177837e38 erg/s in 13.598-100 eV (Q_star from the ledger, identical) | the same |
| gas volume | sphere of radius 0.10007721 pc = the volume of the 9952 cells (`make_clump_table.py`) | staircase sphere, 9952 cells of (0.0075 pc)^3 |
| density | n_H = n, uniform | n_H = n, uniform |
| outside the gas | vacuum to `rmax = 0.45` pc | vacuum to the box faces at 0.42 pc |
| elements | hydrogen set: H only; metal set: H, He (0.1), C 2.2e-4, N 4e-5, O 3.3e-4, Ne 5e-5, S 9e-6 | the same |
| T_e | hydrogen set: fixed 1e4 K; metal set: `solve_te`, te_min 3e3, te_max 3e4 K | the same |
| diffuse field | transported (`recombination_continuum = 'transported'`), N_dif = no_photons packets | the same |
| dust | none | none |
| packets, launch | 2^20, Sobol, `qmc_seed = 12345` | the same |
| convergence | `conv_crit = 'vol'`, `gas_tol = 5e-3`, `gas_tol_te = 1e-2` (metal set), floor stop, at most 150 iterations | the same |

Not matched: the surface of the resolved sphere is a staircase (the same
volume, a larger area), and the grid resolves the front only to one cell
(0.0075 pc = 0.037 of the diameter).

`run.sh` makes the tables, runs all 29 inputs with `mpirun -np 8` and
executes `clump_single_zone.ipynb` in place.  `sz_analysis.py` holds the
measurements; the notebook imports it, and `python3 sz_analysis.py` prints
the same tables and writes `sz_hlines.png`, `sz_hstate.png`,
`sz_haxis.png` (hydrogen set), `sz_lines.png`, `sz_state.png`,
`sz_axis.png` (metal set), and the line images `sz_line_images.png` and
ratio maps `sz_line_ratio_maps.png`; executing the notebook writes the same
files.

## Measured quantities

* `tau_zone`: `Tau_LyEdge` of the zone run, 2 r n_H x_HI sigma_HI on its
  single state.
* x_HII, x_HeII, T_e: the zone value against the volume average over the
  gas cells of the resolved run; for T_e also the n_e^2-weighted average.
* abs: star photons absorbed in the gas (H0 + He0 + He+), from the photon
  ledger of the final pass.  Q_star = 1.0645e49 /s in all runs.
* lines: luminosities of `_lines.txt`, zone over resolved.
* hydrogen set: the hydrogen recombinations to n >= 2,
  N_B = (star + diffuse photons absorbed by H0) - (Lyman continuum emitted),
  from the ledger rows `star` and `dif1 HI`.  At fixed T_e, L(H beta)
  follows N_B.

All values below are from the runs in this directory (2^20 packets,
`qmc_seed = 12345`, MoCHII.x of 2026-12-05).  The iteration columns give
the iteration at which the run stopped (by convergence or on the Monte
Carlo floor; see "Convergence and run times").

## Results: hydrogen only, T_e = 1e4 K

| n_H | tau_zone | x_HII zone | <x_HII>_V resolved | abs zone | abs resolved | abs z/r | L(Hb) z/r - 1 | iter z / r | min z / r |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 8.57e-5 | 1.00000 | 1.00000 | 5.1343e42 | 5.1343e42 | 1.0000 | +0.0000 | 24 / 8 | 0.11 / 1.86 |
| 100 | 8.58e-3 | 0.99998 | 0.99998 | 5.1287e44 | 5.1284e44 | 1.0001 | +0.0000 | 24 / 8 | 0.12 / 1.88 |
| 1000 | 0.966 | 0.99975 | 0.99973 | 4.6384e46 | 4.6148e46 | 1.0051 | +0.0000 | 8 / 8 | 0.04 / 1.87 |
| 1500 | 2.69 | 0.99954 | 0.99945 | 9.3071e46 | 9.2425e46 | 1.0070 | +0.0002 | 8 / 8 | 0.04 / 1.88 |
| 2000 | 8.36 | 0.99893 | 0.94293 | 1.4252e47 | 1.3851e47 | 1.0290 | +0.0687 | 8 / 27 | 0.04 / 5.46 |
| 3000 | 2.68e3 | 0.77051 | 0.53136 | 1.6927e47 | 1.6494e47 | 1.0263 | +0.1480 | 34 / 19 | 0.18 / 3.92 |
| 10000 | 2.99e4 | 0.23178 | 0.06804 | 1.6927e47 | 1.8044e47 | 0.9381 | -0.0257 | 18 / 114 | 0.09 / 25.46 |

Lyman continuum of the recombinations (ledger row `dif1 HI`):

| n_H | LyC escaped/emitted, zone | the same, resolved | N_B zone/resolved | L(Hb) zone/resolved |
|---|---|---|---|---|
| 10 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 100 | 0.9972 | 0.9971 | 1.0000 | 1.0000 |
| 1000 | 0.7465 | 0.7345 | 1.0001 | 1.0000 |
| 1500 | 0.4864 | 0.4700 | 0.9989 | 1.0002 |
| 2000 | 0.2032 | 0.2653 | 1.0630 | 1.0687 |
| 3000 | 0.0007 | 0.1835 | 1.1409 | 1.1480 |
| 10000 | 0.0001 | 0.0477 | 0.9654 | 0.9743 |

![hydrogen set, state](sz_hstate.png)
![hydrogen set, axis](sz_haxis.png)

Reading.

* Up to tau_zone = 2.7 (n_H <= 1500) the single zone is exact to the
  Monte Carlo noise: absorbed star photons agree to 0.7 %, L(H beta) to
  2e-4, and the zone x_HII equals the volume average of the resolved cells.
  This holds although the edge depth reaches a few: as long as the clump is
  ionized throughout, x_HI is small everywhere and its spatial variation
  does not change the absorptions to first order.
* At n_H = 2000 the front enters the far side of the resolved sphere
  (`sz_haxis.png`: x_HII drops at 0.47 pc from the star) while the single
  state stays at x_HII = 0.999; at 3000 the resolved front sits near the
  center and the zone has x_HII = 0.77 against <x_HII>_V = 0.53.  The zone
  overestimates the ionized fraction by up to 0.24 because its x_HI is the
  same in the lit and the shadowed half.
* The error in L(H beta), +7 % and +15 %, is not that error in x_HII: it is
  the escape of the diffuse Lyman continuum.  The second table accounts for
  it to within 0.8 %: N_B from the ledger and L(H beta) move together.  In
  the zone every point of the gas is surrounded by gas of the same x_HI, and
  at tau_zone = 2.7e3 the recombination photons to n = 1 are all absorbed
  again (escape 0.07 %, case B).  In the resolved sphere the ionized gas is
  a skin facing the star and the vacuum, and 18 % of its Lyman-continuum
  photons leave it, so the count of Balmer recombinations is lower.  A
  single zone with an ionization front inside it forces case B on gas that
  is in part between case A and case B.
* At n_H = 10000 both runs absorb every star photon that meets the gas.  The
  zone's 1.6927e47 /s is Q_star (1 - cos theta)/2 with sin theta = 0.1/0.4
  (1.690e47); the resolved sphere absorbs 6.6 % more because its staircase
  surface has a larger cross-section seen from the star than the sphere of
  the same volume.  The L(H beta) ratio, -2.6 %, is this geometric
  difference and the remaining 4.8 % escape of the Lyman continuum.  The
  resolved run stopped on the Monte Carlo floor after 114 iterations (a
  front one cell wide).

## Results: H, He, C, N, O, Ne, S, solve_te

| n_H | tau_zone | x_HII z / r | x_HeII z / r | T_e zone | <T_e>_V r | <T_e>_ne2 r | abs z/r | iter z / r | min z / r |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 1.29e-4 | 1.00000 / 1.00000 | 0.393 / 0.991 | 6985 | 8300 | 8301 | 1.429 | 24 / 8 | 1.34 / 5.21 |
| 100 | 1.15e-2 | 0.99997 / 0.99997 | 0.955 / 0.990 | 7656 | 8444 | 8443 | 1.075 | 24 / 8 | 1.31 / 5.45 |
| 1000 | 1.23 | 0.99968 / 0.99967 | 0.998 / 0.997 | 8489 | 9044 | 9044 | 1.047 | 8 / 31 | 1.20 / 14.75 |
| 1500 | 3.67 | 0.99937 / 0.99924 | 0.995 / 0.978 | 8678 | 9156 | 9153 | 1.056 | 11 / 56 | 1.22 / 24.99 |
| 2000 | 18.3 | 0.99765 / 0.84697 | 0.962 / 0.709 | 9179 | 8399 | 9263 | 1.094 | 42 / 78 | 1.42 / 46.64 |
| 3000 | 3.46e3 | 0.70342 / 0.44807 | 0.357 / 0.357 | 8701 | 5952 | 9328 | 1.010 | 38 / 80 | 1.38 / 45.04 |
| 10000 | 3.13e4 | 0.19688 / 0.05744 | 0.069 / 0.039 | 7153 | 3462 | 9441 | 0.940 | 16 / 83 | 1.24 / 41.04 |

L(zone)/L(resolved) - 1:

| n_H | tau_zone | H beta | He I 5876 | [O III] 5007 | [O II] 3726+29 | [N II] 6584 | [S II] 6716+31 | [S III] 9531 |
|---|---|---|---|---|---|---|---|---|
| 10 | 1.29e-4 | +0.201 | -0.506 | -0.295 | -0.9997 | -0.997 | -0.906 | -0.898 |
| 100 | 1.15e-2 | +0.080 | +0.062 | +0.405 | -0.990 | -0.941 | -0.506 | -0.429 |
| 1000 | 1.23 | +0.052 | +0.056 | +0.553 | -0.866 | -0.585 | -0.243 | -0.091 |
| 1500 | 3.67 | +0.045 | +0.061 | +0.522 | -0.684 | -0.465 | -0.357 | -0.039 |
| 2000 | 18.3 | +0.208 | +0.347 | -0.192 | +0.287 | +1.006 | +0.267 | +0.190 |
| 3000 | 3.46e3 | +0.166 | -0.301 | -0.9996 | +0.229 | +1.664 | +6.670 | -0.918 |
| 10000 | 3.13e4 | -0.005 | -0.555 | -1.0000 | -0.598 | -0.399 | +5.031 | -0.969 |

![metal set, line ratios](sz_lines.png)
![metal set, state](sz_state.png)
![metal set, axis](sz_axis.png)

The resolved run at n_H = 10 cm^-3 with 8 times the packets:

| run | <x_HeII>_V | <x_HeIII>_V | <T_e>_V | O+ | O2+ | O3+ | Gamma_HeII mean | Gamma_HeII median | L(H beta) | L[O III] 5007 | L[O II] 3726+29 | min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `zone_n00010` | 0.394 | 0.607 | 6985 | 0.0005 | 0.511 | 0.488 | 4.97e-11 | 4.97e-11 | 2.400e30 | 2.693e30 | 1.73e27 | 1.34 |
| `car_n00010` (2^20) | 0.991 | 0.009 | 8300 | 0.400 | 0.592 | 0.008 | 5.40e-11 | 1.61e-14 | 1.997e30 | 3.818e30 | 5.12e30 | 5.21 |
| `car_n00010_2p23` (2^23) | 0.928 | 0.072 | 7372 | 0.001 | 0.943 | 0.056 | 6.01e-11 | 1.88e-13 | 2.209e30 | 5.747e30 | 5.26e27 | 26.39 |

(Gamma_HeII in s^-1; ion fractions are volume means.)

Reading.

* With metals the two runs disagree already at tau_zone = 1e-4, and by
  large factors in the low ions ([O II] 3e-4, [N II] 3e-3 of the resolved
  value).  The hydrogen set shows that the transfer of the H-ionizing
  photons is not the cause.  The cause is the Monte Carlo sampling of the
  photons above 35 eV (O+ -> O2+) and 54.4 eV (He+ -> He2+) in the
  resolved cells.  At n_H = 10 cm^-3 a cell of (0.0075 pc)^3 is crossed in
  one iteration by few such packets: the median Gamma_HeII of the cells is
  3e-4 of their mean.  A cell that no hard packet crossed in an iteration
  gets no O+ and He+ ionization and drops to O+ and He+, and the ionization
  balance, nonlinear in the rates, turns the noise into a bias toward low
  ions and, through the cooling, toward a higher T_e.  The single zone
  integrates every packet that crosses the clump into one rate and has no
  such bias.  With 8 times the packets the resolved run moves toward the
  zone in every column (O+ from 0.40 to 0.001, x_HeIII from 0.009 to 0.072,
  <T_e>_V from 8300 to 7372 K, L(H beta) from 2.00e30 to 2.21e30 against
  the zone's 2.40e30) and is not yet converged in the packet number.  At
  low density the single zone is therefore the more accurate of the two
  runs here; the resolved runs at n_H <= 1500 overstate the low ions.
* What the single zone leaves out at low density is the dilution of the
  starlight across the clump, (0.5/0.3)^2 = 2.8 between its near and far
  side; for an optically thin clump this spreads the ion ratios (O2+/O3+,
  He+/He2+) proportionally to the local flux, which the uniform state
  cannot carry.  The runs here do not isolate this term from the sampling
  bias.
* From tau_zone ~ 10 on, the ionization front lies inside the clump, and
  the single state misrepresents it the way of the hydrogen set, now with
  the thermal balance: the zone's one T_e (7153-9179 K) is neither the
  ionized-gas temperature of the resolved run (<T_e>_ne2 = 9263-9441 K) nor
  its volume average.  At n_H = 2000 (front on the far side) the zone
  overestimates most lines by 20-100 % with [O III] 19 % low.  At
  tau_zone >= 3.5e3 the zone's partly ionized single state loses the
  high-ionization lines of the lit skin ([O III] to 4e-4 and below,
  [S III] to 0.08-0.03, He I 5876 by 30-55 %) and overestimates [S II] by
  factors 6-7.7.
* abs z/r at n_H = 10-1500 follows the larger x_HeIII and lower T_e of the
  zone (He+ absorbs more); at 10000 it is the staircase cross-section as in
  the hydrogen set.

## Convergence and run times

The wall times are those of `Total Execution Time` in the logs (8 MPI
ranks), also in `walltime.txt`.  Every run uses `conv_crit = 'vol'` with
the floor stop (`stop_on_noise_floor`) and `gas_niter = 150`, and every run
stopped before that limit.  The zone runs stopped in 8-42 iterations
(0.04-1.42 min): at n_H = 10 and 100 (both sets) and 3000 (metal set) on
the Monte Carlo floor, the others by convergence.  The resolved runs
converged in 8-56 iterations except those with the front inside the
sphere: the metal set at n_H = 2000, 3000 and 10000 stopped on the Monte
Carlo floor after 78, 80 and 83 iterations (41-47 min), the hydrogen set at
10000 after 114 (25.5 min).  In these runs the front is one cell wide and
its cells flip between iterations by the packet noise; the last step of the
floor measures is 6e-4 to 1.3e-3 in He0-He+ (metal set) and 1.3e-3 in x_HII
(hydrogen set), far below the cap 10 gas_tol = 0.05.  The 2^23 run took
26.4 min.

## Line images and line-ratio maps (intrinsic emission)

The images project the code's emissivities (`<run>_emis.h5`) with
`EmisData.line_map` of `tools/python/mochii_output.py`, which spreads each
clump's luminosity over its disk in proportion to the chord $2\sqrt{R^2-b^2}$
through a uniform sphere (and each cube cell over its square), so every image
sums to the line luminosity; `tools/python/line_maps.py` adds the doublets and
draws the maps. **They are intrinsic emission: no dust or gas attenuation
along the line of sight is applied.** Ratio maps are grey where the
denominator line (for [S II] 6716/6731 the [S II] sum) is below `mask_frac` of
its brightest pixel or where either line is zero. $4\pi\sum I\,A_{\rm pix}$
equals `EmisData.line_luminosity` to better than 1e-14 for every line and run
(the table in the notebook).

`sz_line_images.png` shows H alpha 6563, H beta 4861, [N II] 6584, [S II] 6716+6731,
[O II] 3726+3729 and [O III] 5007 of the single zone and the 112^3 grid side
by side at n_H = 1000 and 3000 cm^-3 (metal set), and H alpha, H beta of the
hydrogen-only pair at 3000 cm^-3 (no metals, no metal lines), seen along +x
with the star below; `sz_line_ratio_maps.png` the five ratios (`mask_frac` =
1e-3).

![line images](sz_line_images.png)
![line ratios](sz_line_ratio_maps.png)

The single zone is a uniform sphere, so its ratio maps are flat. At n_H = 3000
the grid resolves the front at z of about 0 and its stratification ([O III]/H
beta 2.7 in the median pixel of the lit gas, the low-ionization ratios rising
toward the front); the zone has one partly ionized state with [O III]/H beta =
9e-4 (grid 2.47), [S II]/H alpha = 0.79 (grid 0.12), and [S II] 6716/6731 =
0.72 at its single n_e of 2219 cm^-3, against 0.66 in the ionized gas of the
grid. At n_H = 1000 the grid maps carry the sampling bias of the packets above
35 eV described above: the streaks along z in [N II], [O II] and [O III]
follow the few hard packets that cross a cell in one iteration, and the grid's
[O II]/H beta = 2.67 against the zone's 0.34 is mostly that bias. The 112^3
ratio maps of the metal set at n_H <= 1500 are not converged in the packet
number, and their pixel structure in the low-ionization ratios is not
physical.

## Limits

* The resolved grid has 26.7 cells across the clump and resolves the front
  only to one cell; it is not a converged reference for n_H >= 2000.  At
  n_H <= 1500 with metals the resolved runs carry the sampling bias above
  and are not a converged reference either; the 2^23 run shows the
  direction, not the limit.
* The staircase surface and the sphere differ in the area seen from the
  star by 6.6 % (n_H = 10000); this enters every comparison at full
  absorption.
* One geometry only: the clump radius is a quarter of the distance to the
  star, and the dilution across the clump (factor 2.8) is not varied.
* The diffuse field is transported (`recombination_continuum =
  'transported'`) with N_dif = no_photons packets; the log line "diffuse
  field: L = ..., 1048576 packets" confirms it for these runs.
