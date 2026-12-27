# clump_filling_factor

A Stromgren sphere whose gas sits in small identical clumps of volume
filling factor eps, compared with the classical result: the ionized region
of a medium of filling factor eps has the radius

    R_S(eps) = [3 Q / (4 pi eps n_H^2 alpha_B)]^(1/3) = R_S(1) eps^(-1/3)

and its recombination-line luminosity does not depend on eps when every
ionizing photon is absorbed.  A second pair of runs with metals and the
thermal balance recovers eps from the line ratios in the way of Osterbrock &
Flather (1959, ApJ 129, 26): the density of the ionized gas measured by a
collisional doublet against the rms density from L(H beta) and the volume.

## Runs

| input | medium | eps (F_VOL) | clump radius | rmax [pc] | clumps | packets | physics |
|---|---|---|---|---|---|---|---|
| `hhe_eps1.in` | smooth sphere, 64^3 `car`, xmax 1.0 pc | 1 | - | 0.95 | (117408 gas cells) | 2^20 | H + He, T_e = 1e4 K |
| `hhe_eps030.in` | clumps | 0.30 | 0.01 pc | 1.34 | 721794 | 2^21 | H + He, T_e = 1e4 K |
| `hhe_eps010.in` | clumps | 0.10 | 0.01 pc | 2.0 | 799987 | 2^22 | H + He, T_e = 1e4 K |
| `hhe_eps003.in` | clumps | 0.03 | 0.01 pc | 3.8 | 1646156 | 2^21 | H + He, T_e = 1e4 K |
| `hhe_eps001.in` | clumps | 0.01 | 0.01 pc | 7.9 | 4930389 | 2^21 | H + He, T_e = 1e4 K |
| `metal_eps1.in` | smooth sphere, 64^3 `car` | 1 | - | 0.95 | - | 2^20 | + C, N, O, Ne, S, `solve_te` |
| `metal_eps010.in` | clumps | 0.10 | 0.02 pc | 2.35 | 162222 | 2^20 | + C, N, O, Ne, S, `solve_te` |

Common to all: n_H = 1000 cm^-3 in the gas (`clump_nH`, `nH_const`), He/H =
0.1, a 4e4 K blackbody of 3.177837e38 erg/s in 13.598-100 eV at the origin,
the transported diffuse field (`recombination_continuum = 'transported'`),
no dust, `conv_crit = 'vol'` with `gas_tol = 5e-3` and the Monte Carlo floor
stop (`stop_on_noise_floor`), Sobol launch with `qmc_seed = 12345`,
`absorption_ledger = .true.` (the photon ledger in the log).  Clumps start at
`rmin = 0.05` pc so that no clump sits on the star.

Choice of the clump size.  An ionized clump is optically thin at the Lyman
edge only if r_c is small compared with R_S: with x_HI ~ n_H alpha_B 4 pi
r^2/(Q sigma), the edge depth of a clump at a fixed fraction of R_S(eps)
scales as (R_S(1)/r_c) eps^(-2/3) and does not depend on n_H or Q.  The mean
free path between clumps, lambda = 4 r_c/(3 eps), relative to R_S(eps)
scales the same way, and the number of clumps inside a sphere a fixed
multiple of R_S is independent of eps, ~ 2 (R_S(1)/r_c)^3.  With r_c =
0.01 pc = R_S(1)/69 this gives 0.7-4.9 million clumps; the smallest eps is
the hardest case on both counts (lambda/R_S = 0.41 at eps = 0.01).  rmax is
the larger of 1.3 R_S and R_S + 3.5 lambda, so that the star's photons meet
several neutral clumps beyond the front.

Run with `./run.sh` (7 runs with 8 threads each, then the notebook).  The
measurements are in `ff_analysis.py`; `clump_filling_factor.ipynb` imports
it and holds the tables, the figures and the reading of them (saved with
its output cells); `python3 ff_analysis.py` prints the same tables and
writes the same figures; executing the notebook writes them too:

| file | content |
|---|---|
| `ff_profiles.png`, `ff_scaling.png` | shell mean x_HII against d/R_S,eff; the radii against eps |
| `ff_hbeta.png`, `ff_tau.png` | L(H beta)/Q_star against eps; Lyman-edge depth of the clumps |
| `ff_line_images_metal.png`, `ff_line_ratio_maps_metal.png` | six line images and five ratio maps of the metal pair |
| `ff_line_images_hhe.png`, `ff_line_ratio_maps_hhe.png` | H alpha and He I 5876 images and the He I 5876/H beta map of the H + He runs, radii in R_S(eps) |
| `ff_projected_profiles_{hhe,metal}_{pc,RS}.png` | annulus-mean intensity of the lines and the ratios of the annulus sums |
| `ff_radial_profiles_{hhe,metal}_{pc,RS}.png` | shell means of the state and the line emissivity per shell volume |

Every run writes `<run>_emis.h5` (`emis_output = .true.`), the leaf line
emissivities that the images and the profiles project.

## Measured quantities

* Q_star: photons/s emitted by the star in 13.598-100 eV, the `star` row of
  the photon ledger of the final pass (log).  1.0645e49 /s in every run.
* Q_H,eff: case-B hydrogen recombinations per second implied by the ledger,
  star photons absorbed by H0 + helium diffuse photons absorbed by H0 - H I
  continuum photons absorbed by He0 - H I continuum photons that escape.
  In equilibrium alpha_B sum(n_e n_p V) equals it.
* R_S,cl = [3 Q_star/(4 pi eps n_H^2 alpha_B) + rmin^3]^(1/3), the textbook
  radius (n_e = n_p = n_H).  R_S,eff: the same with Q_H,eff and with n_e/n_p
  replaced by the measured eta = sum(n_e n_p V)/sum(n_p^2 V) (1.053-1.081:
  the electrons of He+).  alpha_B(H, 1e4 K) = 2.58326e-13 cm^3/s, read from
  the code's own table (`src/hydrogenic_recombination_data.inc`, Storey &
  Hummer 1991 cascade), so the comparison tests the geometry and not the
  atomic data.
* R_eq = [3 sum_i x_HII,i V_i/(4 pi F_VOL) + rmin^3]^(1/3): the radius of a
  sphere that holds the ionized clump volume at the realized filling factor.
* R_50: where the volume-weighted mean x_HII of the clumps in shells of
  width R_S,cl/40 first drops below 0.5 going outward; R_90 and R_10 the
  same at 0.9 and 0.1.  R_10 - R_90 is the width of the transition.
* lambda = 4 r_c/(3 eps), the mean free path between clumps.
* L(H beta) from `_lines.txt`; the case-B expectation L_exp = Q_H,eff
  (4 pi j_Hbeta/n_e n_p)/alpha_B with 4 pi j/(n_e n_p) = 1.23700e-25
  erg cm^3/s (1e4 K, 1e3 cm^-3, `data/atomic/sh95_hi_caseB.txt`).
* tau_in, tau_sh: median `Tau_LyEdge` of the clumps at d < 0.5 R_50 and at
  0.5-0.9 R_50.

## Results (H + He, T_e = 1e4 K)

| run | Q_H,eff [1/s] | f_esc (star) | R_S,cl | R_S,eff | R_eq | R_50 | R_10 - R_90 | lambda | L(Hb) [erg/s] | L/L_exp | tau_in | tau_sh (p90) | wall [min] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| eps 1 (car) | 1.0461e49 | 1.6e-85 | 0.6944 | 0.6727 | 0.6797 | 0.6788 | 0.0376 | - | 5.0183e36 | 1.0018 | - | - | 11.4 |
| eps 0.30 | 1.0441e49 | 7.5e-8 | 1.0373 | 1.0048 | 1.0247 | 1.0129 | 0.1040 | 0.0444 | 4.9824e36 | 0.9965 | 0.085 | 0.46 (1.3) | 61.5 |
| eps 0.10 | 1.0447e49 | 6.8e-4 | 1.4961 | 1.4502 | 1.5234 | 1.4728 | 0.3780 | 0.1333 | 4.9958e36 | 0.9987 | 0.18 | 1.1 (5.3) | 66.2 |
| eps 0.03 | 1.0414e49 | 3.7e-3 | 2.2348 | 2.1712 | 2.3765 | 2.1932 | 1.0876 | 0.4444 | 4.9491e36 | 0.9924 | 0.43 | 3.7 (98) | 41.8 |
| eps 0.01 | 1.0397e49 | 8.0e-3 | 3.2231 | 3.1433 | 3.6641 | 3.0495 | 2.4890 | 1.3333 | 4.9387e36 | 0.9920 | 0.92 | 15 (176) | 61.4 |

Radii in pc.  Scaling with eps:

| eps | eps^(-1/3) | R_50/R_50(1) | R_eq/R_eq(1) | R_50/R_S,eff | R_eq/R_S,eff |
|---|---|---|---|---|---|
| 1 | 1 | 1 | 1 | 1.0090 | 1.0103 |
| 0.30 | 1.4938 | 1.4923 | 1.5077 | 1.0081 | 1.0199 |
| 0.10 | 2.1544 | 2.1697 | 2.2413 | 1.0155 | 1.0504 |
| 0.03 | 3.2183 | 3.2311 | 3.4965 | 1.0101 | 1.0945 |
| 0.01 | 4.6416 | 4.4927 | 5.3911 | 0.9702 | 1.1657 |

Reading:

* The half-ionization radius follows the eps^(-1/3) law: R_50/R_50(1)
  differs from eps^(-1/3) by -0.1%, +0.7%, +0.4% at eps = 0.30, 0.10, 0.03,
  and by -3.2% at eps = 0.01, where the medium is porous (lambda/R_S = 0.41).
  Against the Stromgren radius of the measured photon budget, R_50/R_S,eff
  = 1.008-1.016 for eps >= 0.03 and 1.009 for the smooth sphere; the +1%
  is common to the smooth run, so it is the definition of R_50 on a shell
  mean, not the clumps.
* The ionized volume, R_eq, exceeds R_S,eff by 2, 5, 9.5 and 17% at
  eps = 0.30-0.01.  This is the partly ionized clumps: a clump at the front
  that absorbs the photons reaching it holds x_HII ~ 0.5 in its one zone,
  counts with x V in R_eq but recombines as x^2 V.  The excess grows as the
  edge depths of the clumps grow (tau_sh above).
* The width of the transition is 2.3, 2.8, 2.4, 1.9 lambda for eps =
  0.30-0.01.  For opaque neutral clumps placed at random, the probability
  that a ray from the star is not yet blocked falls as exp(-s/lambda), whose
  drop from 0.9 to 0.1 spans lambda ln 9 = 2.2 lambda; the measured widths
  agree with that estimate within its crudeness (the shell mean of x_HII is
  not the transmission).  The smooth sphere has 0.038 pc, 1.2 cells: the
  front is not resolved there.
* L(H beta)/Q_star = 4.714, 4.680, 4.693, 4.649, 4.639 x 1e-13 erg from
  eps = 1 to 0.01: independent of eps to 1.6%.  Of that, the escape through
  the gaps between neutral clumps is 0.8% at eps = 0.01 (f_esc), and
  L/L_exp falls from 1.002 to 0.992: in the clumpy runs the written state
  recombines 0.1-0.8% fewer photons than the final transport pass absorbed,
  the residual of a state that is still flickering (d_x below) rather than
  a loss in the ledger.
* tau_LyEdge: inside 0.5 R_50 the median edge depth of a clump is 0.08 at
  eps = 0.3 and 0.92 at eps = 0.01; beyond, the clumps near the front have
  medians of 0.5-15.  The single zone is a fair model of an ionized clump
  only for eps >= 0.1 in the inner half; the clumps at the front are
  unresolved skins and cores in every run.

### Convergence

The stopping test is the code's floor stop (`stop_on_noise_floor`,
UserGuide Section "Convergence of the gas iteration"): every measure
(x_HII, He0-He+, and T_e in the metal runs) must either decay (step
contraction ratio rho < 0.95 and the remaining change extrapolated from
it below the tolerance) or sit on a Monte Carlo floor, that is a step that
no longer decays (rho >= 0.95), a last step d below 10 gas_tol = 0.05
(10 gas_tol_te = 0.1 for T_e), and no net drift of the signed step in each of three
consecutive eight-iteration windows (Student t < 2.365). The log prints
the verdict and, per measure, d, rho and the cap.

| run | packets | gas_niter | stop | d_x | d_He | d_T | dV24/V | t24 |
|---|---|---|---|---|---|---|---|---|
| H + He, eps 1 | 2^20 | 200 | floor, 113 iterations | 2.2e-3 | 5.2e-3 | - | +2.4e-4 | 1.22 |
| H + He, eps 0.30 | 2^21 | 150 | floor, 73 | 1.4e-2 | 2.4e-2 | - | +5.4e-4 | 1.76 |
| H + He, eps 0.10 | 2^22 | 60 | floor, 55 | 3.3e-2 | 4.8e-2 | - | +6.8e-4 | 1.13 |
| H + He, eps 0.03 | 2^21 | 60 | none (limit reached) | 8.7e-2 | 0.112 | - | -5.6e-4 | 0.72 |
| H + He, eps 0.01 | 2^21 | 60 | none (limit reached) | 0.125 | 0.152 | - | -3.3e-4 | 0.38 |
| metal, eps 1 | 2^20 | 300 | floor, 107 | 1.7e-3 | 5.3e-3 | 6.3e-3 | +3.9e-4 | 2.76 |
| metal, eps 0.10 | 2^20 | 200 | floor, 68 | 3.1e-2 | 5.0e-2 | 1.4e-2 | -2.8e-4 | 0.20 |

d: the L1 step of the last iteration.  dV24/V: the sum of the signed step
s_x over the last 24 iterations, the relative change of the ionized volume
(one third of it is the change of R_eq); t24 its Student statistic (2.07 is
the two-sided 95% point for 23 degrees of freedom).  The notebook plots both
histories.

* eps = 0.03 and 0.01 did not stop: their He0-He+ step stays at a floor of
  0.112 and 0.152, above the cap 0.05.  They show no net drift (t24 = 0.72,
  0.38): their states flicker about a stationary mean, and the measurements
  of the tables are those of the last iteration of that flickering state.
* The smooth metal sphere passed the three eight-iteration windows, but the
  24-iteration window resolves a growth of the ionized volume by 3.9e-4
  (t24 = 2.76), 1.3e-4 in R_eq, below the digits of the tables.
* The floor of the clump runs is not the Monte Carlo noise of the packet
  count.  hhe_eps010 run with 2^20, 2^21 and 2^22 packets gives a floor
  (mean step of the last 16 iterations) d_x = 4.72e-2, 4.01e-2, 3.33e-2 and
  d_He = 6.35e-2, 5.66e-2, 4.84e-2: it falls as N^-0.25, where Monte Carlo
  noise would fall as N^-0.5.  A clump in the shadow of other clumps is
  crossed by few packets, and its photoionization rate changes by factors
  of a few from one iteration to the next (in metal_eps010 the median
  change of ln Gamma between two passes is 0.9 for the clumps whose T_e
  jumps, against 0.027 for an ionized clump); more packets move the edge of
  that shadowed region outward but leave the clumps beyond it as noisy.  At
  this rate the He0-He+ floor of eps = 0.03 and 0.01 reaches the cap 0.05
  with about 51 and 180 million packets (24 and 85 times 2^21; not run).
  This is a limit of the single-zone clump: its one state switches between
  ionized and neutral as a whole, where a resolved clump would move its
  front by a fraction of its size.

## Metals and the thermal balance: eps from the line ratios

The density of the gas that emits a collisional doublet, n_diag, from the
ratio with PyNeb 1.1.31 (`getTemDen`, default atomic data: S II
RGJ19/TZ10) at the T_e of that line's own emission in the model; the rms
density n_rms = [L(H beta)/(V 4 pi j_Hbeta/(n_e n_p))]^(1/2) with V =
(4 pi/3) R_50^3 and the coefficient at the H beta-weighted T_e; then
eps_est = eta n_rms^2/n_diag^2, since L(H beta) = eps V <n_e n_p> 4 pi j/(n_e
n_p) and n_e = eta n_p.  "pyneb@model" is PyNeb's ratio at the
emission-weighted n_e and T_e of the model, against the model's own ratio:
the difference of the two atomic data sets.

| run | T(H beta) [K] | R_50 [pc] | n_rms | line | ratio (model) | PyNeb at model n_e, T_e | n_e of the emitting gas (model) | n_diag | eps_est | wall [min] |
|---|---|---|---|---|---|---|---|---|---|---|
| eps 1 | 8541 | 0.6509 | 1022.2 | [S II] 6716/6731 | 0.9135 | 0.9377 | 877.7 | 965.9 | 1.206 | 70.5 |
| eps 1 | 8541 | 0.6509 | 1022.2 | [O II] 3729/3726 | 0.7834 | 0.7922 | 1015.5 | 1048.0 | 1.025 | |
| eps 0.10 | 8625 | 1.4090 | 322.2 | [S II] 6716/6731 | 0.9741 | 0.9859 | 702.2 | 735.4 | 0.206 | 66.7 |
| eps 0.10 | 8625 | 1.4090 | 322.2 | [O II] 3729/3726 | 0.7967 | 0.8020 | 965.5 | 983.6 | 0.115 | |

Both doublets are written by the code (diagnostic line set, vacuum
wavelengths 6718.29/6732.67 and 3729.84/3727.09 A).  Reading:

* [O II] returns eps = 1.025 for the smooth sphere and 0.115 for eps = 0.1
  (0.113 after dividing by the smooth result): the method works to ~15%.
  O+ lives in the fully ionized part of a clump as well as at the front, so
  its emission-weighted n_e (966 cm^-3 in the clumps) is close to n_H.
* [S II] returns 1.21 and 0.21.  S+ (ionization potential 23.3 eV) is
  confined to the partly ionized gas at the front; there n_e = x_e n_H is
  low (878 cm^-3 in the smooth sphere, 702 in the clumps), and a single-zone
  clump at the front has one mean x_e for its whole volume, so the [S II]
  density is that of a diluted mixture.  In a resolved clump the S+ would
  sit in a thin skin at the ionization front.  The [S II] bias is therefore
  larger with clumps than in the smooth sphere, and part of it is the
  single-zone approximation, not the diagnostic.
* The atomic data of PyNeb and of the code differ by 2.6% (S II) and 1.1%
  (O II) in the ratio at the same n_e and T_e.
* metal_eps010.in uses clumps of 0.02 pc (162222 clumps): with the 8e5
  clumps of 0.01 pc the thermal solve of the first iteration alone took
  9.4 min on 8 ranks.  Both metal runs stopped on the Monte Carlo floor
  (107 and 68 iterations; see Convergence above).

Osterbrock & Flather (1959, ApJ 129, 26; bibliographic data and abstract
checked on NASA ADS, 1959ApJ...129...26O) used [O II] 3729/3726 in the Orion
nebula and found that only about one-thirtieth of the volume holds the gas.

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
equals `EmisData.line_luminosity` to better than 1e-13 for every line and run
(the table in the notebook).

`ff_line_images_metal.png` shows H alpha 6563, H beta 4861, [N II] 6584, [S II] 6716+6731,
[O II] 3726+3729 and [O III] 5007 of the metal pair (smooth sphere and eps =
0.10) seen along +z in the same frame of +-2.4 pc, and
`ff_line_ratio_maps_metal.png` the five ratios (`mask_frac` = 1e-3). The H +
He runs are in "H alpha images of the H + He runs" below.

![line images, metal pair](ff_line_images_metal.png)
![line ratios, metal pair](ff_line_ratio_maps_metal.png)

The smooth sphere has the textbook stratification: [O III]/H beta = 2.6
inside, the low-ionization ratios rising at the edge. The clumps spread the
same structure over a thick, ragged front of partly ionized clumps: [S II]/H
alpha = 0.45 in the image totals against 0.105, [N II]/H alpha 0.30 against
0.18, [O III]/H beta 1.46 against 2.6, with H alpha equal to 0.1%. The [S II]
excess is mostly the single zone at the front (the [S II]-weighted n_e is 702
cm^-3 against 953 for H alpha), the same bias that makes the [S II] density
underestimate eps above.

## Radial profiles about the star

The smooth sphere and the clumps of every filling factor are symmetric about
the star in the mean. 60 shells run from the star to the outermost gas of each
run; each figure is drawn against r in pc (`_pc`) and in units of R_S(eps)
(`_RS`, the R_S,cl of the tables). The projected profiles
(`ff_projected_profiles_*.png`, seen along +z) hold the six lines and five
ratios of the metal pair, and H alpha, He I 5876 and He I 5876/H beta of the
H + He runs; the shell profiles (`ff_radial_profiles_*.png`) hold the state
and the line emissivities (T_e of the H + He runs is fixed at 1e4 K).

The profiles are computed by `tools/python/line_maps.py`
(`radial_profiles`). A leaf cut by a bin edge is split exactly: a clump (a
uniform sphere) shares its volume between shells by the closed-form volume of
the intersection of a sphere and a ball, and between annuli by the volume of
the sphere inside a cylinder (Gauss-Legendre over its height); a cube leaf
shares its area between annuli by the exact rectangle-disk overlap and its
volume between shells by 8^3 sub-cubes. The state is averaged over the gas
volume of each shell, the line emissivity is the shell luminosity per
geometric shell volume, and the projected intensity is the annulus luminosity
over 4 pi times the annulus area. Ratio profiles are ratios of the annulus
luminosities, blank where the masking line is below `mask_frac` = 1e-3 of its
peak. The shell and annulus sums equal the gas volume and the line
luminosities of the run to within 1.2e-14, and the uniform-sphere checks (analytic
projected profile and shells to 4e-16, the intensity in erg s^-1 cm^-2 sr^-1
to 8e-14, Monte Carlo references within 2.1 sigma) are in the notebook. The
lines are the intrinsic emission.

![projected profiles, H + He, r / R_S](ff_projected_profiles_hhe_RS.png)
![projected profiles, H + He, pc](ff_projected_profiles_hhe_pc.png)
![shell profiles, H + He, r / R_S](ff_radial_profiles_hhe_RS.png)
![shell profiles, H + He, pc](ff_radial_profiles_hhe_pc.png)
![projected profiles, metal pair, r / R_S](ff_projected_profiles_metal_RS.png)
![projected profiles, metal pair, pc](ff_projected_profiles_metal_pc.png)
![shell profiles, metal pair, r / R_S](ff_radial_profiles_metal_RS.png)
![shell profiles, metal pair, pc](ff_radial_profiles_metal_pc.png)

In units of R_S(eps) the H + He profiles cross x_HII = 0.5 together, at
0.976-0.985 R_S for eps = 1 to 0.03 and 0.946 R_S for eps = 0.01 (the metal
pair, cooler than 1e4 K, at 0.936 and 0.941), but the front widens as eps
falls: r(x_HII = 0.1) - r(x_HII = 0.9) = 0.058 R_S for the smooth sphere and
0.10, 0.25, 0.49, 0.77 R_S for eps = 0.3, 0.1, 0.03, 0.01, because clumps at
the same radius see different columns to the star. The smooth metal sphere is
stratified: [O III]/H beta = 3.55 at the center collapses near 0.9 R_S, where
[N II]/H alpha reaches 0.625, [O II]/H beta 6.25 and T_e 9650 K. In the clumps
every ratio ramps over the whole radius ([N II]/H alpha 0.15 at the center to
0.46 at 0.9 R_S, [O III]/H beta 3.0 to 0.04) and [S II]/H alpha reaches 1.5 at
1.2 R_S, beyond the front, the single-zone [S II] of the Limits below.

## H alpha images of the H + He runs

`ff_line_images_hhe.png` shows H alpha 6563 and He I 5876 of the five H + He
runs seen along +z, each in its own frame of +-2.5 R_S(eps) (256^2 pixels;
2.5 R_S holds all the gas of eps = 0.01) so that the fronts line up, with
R_S(eps) drawn as a dashed circle and one color range per line common to all
runs. `ff_line_ratio_maps_hhe.png` is He I 5876/H beta over log ratio -2.5 to
-0.8, grey where H beta is below 1e-3 of its peak: He I comes from the He+
zone and H beta from the H+ zone. H alpha/H beta is not mapped: with T_e
fixed at 1e4 K it is the case-B value in every pixel (2.857 in the totals,
2.857-2.861 in the 5-95% of the pixels of every run). The projected
profiles of the same lines are `ff_projected_profiles_hhe_*.png` above. The
images and the annulus and shell sums return L(H alpha) of `_lines.txt` to
3.4e-6, the rounding of the file.

![H alpha and He I 5876, H + He runs](ff_line_images_hhe.png)
![He I 5876 / H beta, H + He runs](ff_line_ratio_maps_hhe.png)

Radii in units of R_S(eps); I_c is the mean H alpha intensity inside 0.3 R_S.

| eps | I_c/I_c(1) | eps^(2/3) | b_1/2 (H alpha) | I = 0.5 I_c | I = 0.1 I_c | edge width | front width r(0.1) - r(0.9) | b_1/2 (He I) | x_HeII = 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| 1 (car) | 1 | 1 | 0.587 | 0.837 | 0.965 | 0.128 | 0.058 | 0.549 | 0.905 |
| 0.30 | 0.448 | 0.448 | 0.584 | 0.831 | 0.962 | 0.131 | 0.102 | 0.543 | 0.891 |
| 0.10 | 0.215 | 0.215 | 0.587 | 0.820 | 0.986 | 0.166 | 0.253 | 0.542 | 0.878 |
| 0.03 | 0.093 | 0.097 | 0.598 | 0.782 | 1.054 | 0.272 | 0.487 | 0.527 | 0.816 |
| 0.01 | 0.042 | 0.046 | 0.633 | 0.729 | 1.153 | 0.424 | 0.774 | 0.513 | 0.718 |

The central surface brightness follows eps^(2/3), a path R_S ~ eps^(-1/3)
through emission ~ eps n_H^2, to 3% at eps = 0.03 and 9% at 0.01, where part
of the light lies beyond R_S. The half-light radius stays at the smooth value
(0.587 R_S; a uniform emitting sphere of radius r(x_HII = 0.5) = 0.978 R_S
gives 0.595) down to eps = 0.1 and grows by 2% and 8% at 0.03 and 0.01. The
edge, the distance over which the annulus intensity falls from 0.5 to 0.1 of
I_c, is 0.120 R_S for a uniform sphere from the limb alone; beyond that it
widens by 0.01, 0.05, 0.15 and 0.30 R_S for eps = 0.3-0.01, following the
widening of the ionization front. In 3D the shell H alpha emissivity falls
from 0.9 to 0.1 of its inner mean over 0.068, 0.085, 0.194, 0.383 and 0.556
R_S, narrower than the x_HII width because j ~ x_HII^2: those levels sit near
x_HII = 0.95 and 0.32. The He+ zone shrinks against the H+ zone as eps falls
(x_HeII = 0.5 at 0.905 to 0.718 R_S while x_HII = 0.5 stays at 0.946-0.985
R_S), and He I 5876/H beta in the totals falls from 0.117 to 0.078.  The
He0 of the gas absorbs a smaller share of the stellar photons above 24.6 eV
(0.849, 0.852, 0.839, 0.770, 0.652 for eps = 1-0.01), and the partly ionized
clumps (0.1 < x_HII < 0.9) take a growing share of that absorption (0, 0.3%,
4%, 13%, 30%) as the front widens with lambda/R_S = 0.04-0.41.  A single-zone
clump mixes its H0 and He0 uniformly (x_HI = 0.60, x_HeI = 0.89 in the partly
ionized clumps at eps = 0.01), so its H0 takes about half of the helium-
ionizing photons that a resolved clump would give to the He0 layer at its
front.  The same runs with on-the-spot recombination keep the trend
(R_He/R_H = 0.930 at eps = 1 to 0.776 at 0.01, against 0.925 to 0.758
transported): it is not the escape of the diffuse helium continuum from the
thin ionized clumps.  The `clump_single_zone` example measures the effect
for one clump with its front inside: He I 5876/H beta is 0.074 against 0.124
for the resolved sphere at n_H = 3000 cm^-3, and 0.052 against 0.116 at
10^4 cm^-3.  The He+ deficit is therefore mostly an error of the single-zone
clump; the He results of this example hold for eps >= 0.1, where less than
4% of the He0 absorption falls in partly ionized clumps.  In the limit of
small clumps at fixed eps (lambda/R_S -> 0) R_He/R_H does not depend on eps.

## Limits of the single-zone clump

Each clump has one state.  The comparison with the analytic radius is
clean only while the ionized clumps are thin at the Lyman edge (tau_in
above) and the medium is not porous (lambda << R_S); eps = 0.01 meets
neither, and its R_50 falls 3% below the eps^(-1/3) law while its ionized
volume exceeds the photon budget by 17% (in R).  A clump at the front
averages an ionized skin and a neutral core into one partly ionized state;
the photon budget is kept (the ledger closes), but the line emission of the
front, [S II] in particular, is that of the average state.  The
`clump_single_zone` example measures the error of this approximation for one
clump against a resolved sphere.
