# clump_shadow: a clump in the shadow of another

A central blackbody star ($T_\star = 4\times10^4$ K, $3\times10^{38}$ erg/s in
13.6-100 eV) and three clumps in vacuum, read from a table
(`clump_input_file = 'shadow_clumps.h5'`, written by `make_clump_table.py`):

| clump | center [pc] | radius [pc] | $n_{\rm H}$ [cm$^{-3}$] | role |
|---|---|---|---|---|
| F | (0, 0, 1) | 0.20 | $10^4$ | opaque, blocks the star: its cone has half-angle 11.54 deg |
| S | (0, 0, 2) | 0.25 | $10^2$ | wholly in the shadow of F: it subtends 7.18 deg about the same axis, and every ray from the star to S crosses at least 0.31 pc of F |
| C | (1, 0, 1.732) | 0.25 | $10^2$ | same clump and distance as S, 30 deg off the axis, outside the shadow; directly photoionized, it is also the main source of the recombination photons that reach S (center distance from S 1.035 pc) |

H, He, C, N, O, Ne, S, `solve_te` (`te_min` = 1000 K), no dust, $2^{21}$ stellar
packets and as many diffuse packets, Sobol launch (`qmc_seed` = 12345). `transported.in` transports the recombination continuum,
and `on_the_spot.in` differs only in `recombination_continuum = 'on_the_spot'`
and the output name. No stellar photon reaches S, so S can be ionized only by
diffuse photons from the other clumps. In the on-the-spot run it must stay
neutral.

## Files

| file | content |
|---|---|
| `make_clump_table.py` | writes `shadow_clumps.h5` (group `CLUMPS`, columns `X, Y, Z, R_CLUMP, NH`, keywords `N_CLUMPS`, `DIST_CM`) and checks the shadow geometry |
| `transported.in`, `on_the_spot.in` | the two runs |
| `clump_shadow_analysis.py` | reads the rates files and the H$^0$ ledger, and computes the estimate below |
| `plot_clump_shadow.py` | prints the tables and writes `clump_shadow.png`, `clump_shadow_line_images.png` and `clump_shadow_line_ratio_maps.png` (same functions as the notebook, which writes the same files) |
| `clump_shadow.ipynb` | tables, figures and interpretation, saved executed; executing it writes every PNG of this directory |
| `run.sh` | the table, the two runs (8 MPI tasks each, logs `<run>.log`), the figure, the notebook |

## Where the numbers come from

`<run>_rates.h5`: `x_HII`, `T_e`, `n_e`, `Tau_LyEdge`, `Gamma_HI` of each clump
(table order F, S, C). `Ledger_H0` (written with `absorption_ledger = .true.`)
gives the photons absorbed by H$^0$ in each clump [s$^{-1}$], split by source
channel: row 0 the star; rows 1-8 the diffuse channels `dif1 HI` (H recombination
continuum), `dif2 HeI` (He I recombination continuum), `dif4 HeI` (He I
two-photon and line photons that ionize H), and so on (`src/ion_score_mod.f90`).
The channel shows what ionizes S, but not which clump emitted the photon.

## Measurements (2026-12-05, 8 MPI tasks per run)

| run | clump | $x_{\rm HII}$ | $T_e$ [K] | `Tau_LyEdge` | H$^0$ photoionizations by stellar photons [s$^{-1}$] | by diffuse photons [s$^{-1}$] |
|---|---|---|---|---|---|---|
| transported | F | 0.0429 | 3981 | $7.44\times10^4$ | $9.671\times10^{46}$ | $5.17\times10^{46}$ |
| transported | S | 0.0432 | 1000 (floor) | 930 | 0 | $7.40\times10^{43}$ |
| transported | C | 0.99918 | 8145 | 0.801 | $9.261\times10^{45}$ | $9.11\times10^{44}$ |
| on_the_spot | F | 0.0429 | 3984 | $7.44\times10^4$ | $9.671\times10^{46}$ | 0 |
| on_the_spot | S | $4.2\times10^{-22}$ | 1000 (floor) | 972 | 0 | 0 |
| on_the_spot | C | 0.99947 | 7280 | 0.514 | $6.336\times10^{45}$ | 0 |

Both runs converged after 8 iterations (`conv_crit = 'vol'`); wall time 77 s
(transported) and 70 s (on-the-spot), of which 69 s and 65 s is the setup before
the first transport pass.

## Estimate of the photons that ionize S

Assumptions (also in `clump_shadow_analysis.py`):

1. Each emitter is a uniform sphere. Its H Lyman-continuum emission is
   $\alpha_1(T_e)\,n_e n_p V$, spread uniformly over the volume, with the photon
   spectrum $E^2\sigma_{\rm HI}(E)\,e^{-(E-E_{\rm th})/kT_e}$ (Milne relation).
   $\sigma_{\rm HI}$ is the exact hydrogenic cross section (Osterbrock and
   Ferland 2006, Eq. 2.4, as in `src/photo_xsec.f90`), and $T_e$, $n_e$,
   $x_{\rm HII}$, $x_{\rm HI}$ are the code's values for that clump. The
   $\alpha_1$ computed this way agrees with the code's Milne value printed in
   the log ($1.579\times10^{-13}$ cm$^3$ s$^{-1}$ at $10^4$ K).
2. Inside the emitter the photons are attenuated by H$^0$ only (He$^0$ does not
   absorb below 24.6 eV, where nearly all of them lie). Between clumps is vacuum.
3. S absorbs every photon that enters it (`Tau_LyEdge` = 930).
4. Only the H continuum (channel `dif1`) is estimated. The helium channels are
   taken from the ledger.
5. The balance of S counts its own reabsorbed Lyman-continuum photons:
   $[\alpha_B + \alpha_1 P_S]\,n_e n_p V = N_{\rm ext}$. $\alpha_B$ is the Hui
   and Gnedin (1997) fit as coded in `src/recomb_mod.f90`, and $P_S$ the mean
   escape probability of S.

The transfer from an emitter to S is integrated by Monte Carlo over emission
points, energies and directions in the cone of S. The point-source form
$\langle P_{\rm esc}\rangle\,\Omega_S/4\pi$ is printed beside it.

| quantity (transported run) | value |
|---|---|
| C: Lyman-continuum emission, mean escape probability | $3.724\times10^{45}$ s$^{-1}$, 0.778 |
| C: fraction that enters S (point-source form) | 0.01167 (0.01151) |
| C $\to$ S | $4.35\times10^{43}$ s$^{-1}$ |
| F $\to$ S (escape $2.2\times10^{-5}$ from the opaque zone) | $1.8\times10^{40}$ s$^{-1}$ |
| S reabsorbing its own emission | $1.91\times10^{43}$ s$^{-1}$ |
| **H$^0$ photoionizations in S by `dif1`: estimate / MoCHII** | **$6.26\times10^{43}$ / $6.19\times10^{43}$ (MoCHII/estimate 0.988)** |
| helium channels in S (MoCHII ledger) | $1.22\times10^{43}$ s$^{-1}$ (16% of the total) |
| **$x_{\rm HII}$(S): estimate (H only / with the helium channels) / MoCHII** | **0.0381 / 0.0432 / 0.0432** |

**Monte Carlo noise.** The transported run was repeated with four Sobol
scrambles (`qmc_seed` 12345, 101, 202, 303; $2^{21}$ stellar and $2^{21}$
diffuse packets each; only 12345 is kept in this directory):
$x_{\rm HII}$(S) = 0.04319, 0.04343, 0.04332, 0.04325, mean 0.04330 and standard
deviation 0.00010 (0.24%). $\Gamma_{\rm HI}$(S) scatters by 0.48%, and the
ratio of the `dif1` absorption to the estimate is $0.992 \pm 0.004$. An
independent set of six scrambles (12345, 101, 202, 303, 404, 505) gave
$0.04332 \pm 0.00010$. The diffuse field is launched with as many packets as
the stellar field (`src/diffuse_mod.f90`). Of the $5.27\times10^{46}$
diffuse photons s$^{-1}$ absorbed by H$^0$ in the three clumps, S absorbs
$7.4\times10^{43}$ ($1.4\times10^{-3}$), so a few thousand diffuse packets of
each pass end in S, and $2^{21}$ packets resolve its ionization to a few
tenths of a percent; more packets would only lengthen the run. The wall time of the
four runs was 76-83 s, most of it setup (the seed runs did not write
`_emis.h5`). In every run `conv_crit = 'vol'`
declared convergence after 8 iterations.

## Interpretation

1. **The shadowed clump is ionized only by the transported diffuse field.** In
   the on-the-spot run S is neutral to $4\times10^{-22}$ (collisional ionization
   at the 1000 K floor). With the transported continuum it reaches
   $x_{\rm HII}$ = 0.043. That is 84% from the H recombination continuum (about
   two thirds of it from C, one third reabsorbed from S's own recombinations)
   and 16% from the helium channels. The estimate reproduces the code's H$^0$
   absorption to 1.2% and $x_{\rm HII}$(S) to better than 1%. The 1.2%
   exceeds the 0.4% scatter of that absorption, so it is a systematic
   difference between the assumptions of the estimate and the code's
   transport, not noise.
2. **F contributes nothing to S, and that is not only a single-zone artifact.**
   One opaque zone lets $2\times10^{-5}$ of its recombination photons out.
   A real F would have its ionized skin on the face toward the star, so those
   photons would also leave away from S. Only the limb region of the skin can
   see S.
3. **On-the-spot is wrong for the optically thin control clump.** C has
   `Tau_LyEdge` = 0.8. Its Lyman-continuum photons mostly leave (mean escape
   0.78), so C recombines nearly as in case A. With the transported field it is
   more neutral (`Tau_LyEdge` 0.80 against 0.51) and absorbs 46% more stellar
   photons. It is also hotter (8145 K against 7280 K): the ground-state
   recombinations are balanced by stellar photons with a large excess energy,
   not by local photons just above threshold. The opaque F is the same in both
   runs, as on-the-spot assumes.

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
equals `EmisData.line_luminosity` to better than 1e-15 for every line and run
(the table in the notebook).

`emis_output` is on in both inputs (`<run>_emis.h5`); turning it on changed no
number of the rates files, the line tables or the ledger.
`clump_shadow_line_images.png` shows the six lines (H alpha, H beta, [N II] 6584, [S
II] 6716+6731, [O II] 3726+3729, [O III] 5007) of both runs seen along +y,
over 5 decades because S is 3e-4 of the brightest pixel in H alpha;
`clump_shadow_line_ratio_maps.png` the five ratios with `mask_frac` = 1e-5.

![line images](clump_shadow_line_images.png)
![line ratios](clump_shadow_line_ratio_maps.png)

S appears only in the transported run and only in H alpha and H beta: at the
1000 K floor its collisional lines are absent ([N II]/H alpha about 1e-10). In
the on-the-spot run it is dark in every line. C, ionized through, has H
II-region ratios ([O III]/H beta 3.36, [O II]/H beta 0.76, [N II]/H alpha
0.033, [S II] 6716/6731 = 1.31 near the low-density limit) with the
transported field, and weaker collisional lines with on-the-spot ([O III]/H
beta 2.07, [O II]/H beta 0.41), because it is 865 K cooler there. F, opaque,
is the brightest H alpha source with [S II]/H alpha = 0.73 and almost no [O
III], the single-zone mixture of a skin and a core.
## Limits

* **One zone for S.** The diffuse photons from C enter S through its side
  facing C and are absorbed within a column of about $1/\sigma_{\rm HI}$. A real S
  would have a thin ionized skin there and a neutral rest. The one zone spreads
  the same number of ionizations over the whole volume, so the mean $x_{\rm HII}$
  = 0.043 is a volume average, not the state of any gas in S. The total
  photoionization rate (what the estimate checks) is conserved.
* **$T_e$ of S is at the floor** `te_min` = 1000 K in both runs. The weak, soft
  diffuse heating cannot balance the metal cooling above it. The true
  equilibrium of the averaged zone would be colder, which would raise
  $\alpha_B$ and lower $x_{\rm HII}$(S). Molecular chemistry and cooling,
  relevant below 1000 K, are not in the code.
* **C as an emitter** is nearly uniform (`Tau_LyEdge` 0.8), so the estimate's
  uniform-sphere assumption holds well for it. For an opaque emitter it would
  not.
