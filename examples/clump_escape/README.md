# clump_escape: escape of ionizing photons through opaque clumps

A central blackbody star ($T_\star = 4\times10^4$ K, $3\times10^{38}$ erg/s in
13.6-100 eV, $Q = 1.005\times10^{49}$ s$^{-1}$) inside a shell (0.5-4 pc) of
non-overlapping clumps of radius 0.15 pc and $n_{\rm H} = 10^4$ cm$^{-3}$ in
vacuum (`grid_type = 'clump'`, random sequential addition, RSA). H, He, C, N, O,
Ne, S, `solve_te`, transported diffuse field, $2^{19}$ stellar packets, Sobol
launch. Each clump can recombine about 90 times the stellar photons it
intercepts even at the inner edge, so every clump keeps a neutral core
(`Tau_LyEdge` $> 5\times10^4$ in every clump of every run). This is the
picket-fence limit: a stellar photon escapes only along a radial line that meets
no clump. Only `clump_f_cov` changes (0.3, 1, 3); `fcov1_dust.in` adds the
astrodust grains (`global_dgr`, `relative_DGR` = 1, scattering on) to the $f_{\rm cov} = 1$ run.

## Files

| file | content |
|---|---|
| `fcov03.in`, `fcov1.in`, `fcov3.in` | `clump_f_cov` = 0.3, 1, 3 (no dust) |
| `fcov1_dust.in` | `fcov1.in` with dust absorption and scattering |
| `clump_escape_analysis.py` | reads the ledger and the populations, computes the uncovered sky; run as a script it writes `reference_placements.npz` (20 RSA and 20 independent placements for each clump count) |
| `plot_clump_escape.py` | prints the table and writes `clump_escape.png`, then the intrinsic line images `clump_escape_line_images.png` and ratio maps `clump_escape_line_ratio_maps.png`, and the radial profiles `clump_escape_projected_profiles.png` and `clump_escape_radial_profiles.png` (same functions as the notebook, which writes the same files) |
| `clump_escape.ipynb` | the table, the figures and the interpretation, saved executed; executing it writes every PNG of this directory |
| `run.sh` | the four runs (8 MPI tasks each, logs `<run>.log`), the reference ensembles, the figure, the notebook |

## What is measured and where it is read

* **MoCHII escape fraction.** `absorption_ledger = .true.` makes every transport
  pass print a `LEDGER:` table (`src/ion_score_mod.f90`, `ion_score_report_ledger`)
  with the photons emitted and escaping [s$^{-1}$] for each source channel. The
  block labeled `[final pass]` in `<run>.log` is the transport in the written
  state. $f_{\rm star}$ = escaped/emitted of the row `star` (the stellar
  13.6-100 eV band); $f_{\rm dif}$ = the escaping photons of the diffuse rows
  `dif1 HI` ... over the stellar emission. The ledger prints 5 significant
  digits. The rates keywords `L_ESC`/`L_EMIT` are not used here: they are
  energies summed over every transported packet, the 4.78-13.6 eV FUV stratum
  and the diffuse packets included.
* **Uncovered sky of the realized population.** From `<run>_clumps.h5`
  (`save_clump_info`): clump $i$ covers the cone of half-angle
  $\arcsin(r_i/d_i)$ seen from the star; the uncovered fraction is
  $1 - |\bigcup_i {\rm cone}_i|/4\pi$, evaluated exactly for each direction on a
  spherical Fibonacci lattice of $2\times10^6$ directions (with $10^6$ and
  $4\times10^6$ directions the values agree to $3\times10^{-5}$).
* **References.** $e^{-f_{\rm cov}}$ (independent placement: Poisson number of
  clumps on a line), $e^{-\sum_i\Omega_i/4\pi}$ (the same with the realized mean),
  and two ensembles of 20 populations with the same count and radial
  proposal: RSA (the code's rule, another random stream) and independent
  placement (overlaps allowed).

## Measurements (2026-12-05, 8 MPI tasks per run)

| run | $N$ | `F_VOL` | $\sum\Omega_i/4\pi$ | $f_{\rm star}$ (MoCHII) | uncovered sky (realized) | RSA ensemble | independent ensemble | $e^{-\sum\Omega/4\pi}$ | $e^{-f_{\rm cov}}$ | $f_{\rm dif}$ | iterations | wall [s] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fcov03 | 324 | 0.017 | 0.301 | 0.73981 | 0.73979 | 0.7297 ± 0.0116 | 0.7352 ± 0.0113 | 0.74001 | 0.74082 | 2.7e-6 | 18 | 75 |
| fcov1 | 1081 | 0.057 | 1.047 | 0.32593 | 0.32579 | 0.3324 ± 0.0163 | 0.3608 ± 0.0131 | 0.35089 | 0.36788 | 5.3e-6 | 21 | 78 |
| fcov3 | 3244 | 0.171 | 3.040 | 0.01882 | 0.01885 | 0.0202 ± 0.0012 | 0.0468 ± 0.0050 | 0.04785 | 0.04979 | 5.3e-7 | 24 | | 87 |
| fcov1_dust | 1081 | 0.057 | 1.047 | 0.32593 | 0.32579 | | | | | 4.7e-6 | 21 | | 130 |

Every run launches $2^{19}$ stellar packets and, in every pass, as many diffuse
packets (`diffuse field: ... 524288 packets` in the log), with the Sobol
scramble `qmc_seed` = 12345 stated in the input. Ensembles: mean ± standard
deviation of 20 populations. Every run converged
(`conv_crit = 'vol'`, "converged after N iterations" in the log); the setup before
the first transport pass (atomic and grain tables) takes 68-69 s of each wall
time, 105 s with dust. `F_VOL` $\le 0.17$, well
below the RSA jamming limit (about 0.38), and every placement completed.

Stellar photons absorbed (fraction of $Q$, final-pass ledger): H$^0$ 0.248, 0.642,
0.935; He$^0$ 0.012, 0.031, 0.045; metals $\le 1.5\times10^{-3}$ for $f_{\rm cov}$ =
0.3, 1, 3. With dust: H$^0$ 0.6419, dust $4.0\times10^{-4}$, $f_{\rm star}$
unchanged.

## Interpretation

1. **The code reproduces the geometry.** $f_{\rm star}$ equals the uncovered sky
   of the realized population to $3\times10^{-5}$, $1.4\times10^{-4}$ and
   $3\times10^{-5}$. This is below the binomial error for $2^{19}$ independent
   directions ($6.5\times10^{-4}$ at $f = 0.33$) and consistent with the Sobol
   launch. Transmission through the limbs of clumps is negligible: the chord
   optical depth falls below 1 only on a share $\sim\tau_{\rm diam}^{-2} <
   10^{-9}$ of a clump's projected area.
2. **RSA correlation: the main departure from $e^{-f_{\rm cov}}$.** For the
   realized populations, uncovered/$e^{-\sum\Omega/4\pi}$ = 1.000, 0.928 and
   0.394. The ensembles show this is the placement rule, not this one sample.
   Independent placement reproduces $e^{-\sum\Omega/4\pi}$ (0.0468 ± 0.0011
   s.e. against 0.0469 for $f_{\rm cov} = 3$). RSA gives 0.99, 0.92 and 0.43 of
   it. Hard-sphere exclusion keeps clumps at similar distances from lining up
   behind one another, so the projections overlap less than for independent
   clumps and a larger part of the sky is covered. The effect grows with the
   volume filling factor (0.017, 0.057, 0.171). Each realized population lies
   within 1.1 standard deviations of its RSA ensemble. The sample scatter
   (0.016 at $f_{\rm cov} = 1$, 5%) comes from the few large inner clumps.
3. **$\sum\Omega_i/4\pi$ is not $f_{\rm cov}$.** The count is normalized over
   $[r_{\min}, r_{\max}]$, but the centers lie in $[r_{\min}+r_c,
   r_{\max}-r_c]$, which raises the mean $1/d^2$ by 2.8%. The ensemble means
   are 0.306, 1.016-1.021 and 3.05-3.06; the realized 1.047 for $f_{\rm cov} =
   1$ is a $0.8\sigma$ sample fluctuation. Using $e^{-f_{\rm cov}}$ instead of
   $e^{-\sum\Omega/4\pi}$ moves the reference by up to 5% here.
4. **Diffuse photons do not escape in this model.** $f_{\rm dif} \le 5.3\times10^{-6}$,
   resolved by $2^{19}$ diffuse packets (for $f_{\rm cov} = 3$, $5.3\times10^{-7}$):
   the recombination photons are made uniformly in a single zone that stays
   neutral on average ($x_{\rm HII} \le 0.085$, median 0.010 at $f_{\rm cov} = 1$).
   Only those born within a mean free path ($\sim10^{-4}$ of the radius) of the
   surface leave the clump.
5. **Dust has no effect on $f_{\rm star}$ here.** The grains take $4.0\times10^{-4}$
   of the stellar photons out of the H$^0$ share. $f_{\rm star}$ agrees with the
   dust-free run to the 5 digits of the ledger, because the escape is set by
   the empty directions. In the neutral zone the dust-to-H opacity ratio is
   $C_{\rm ext}/(x_{\rm HI}\sigma_{\rm HI}) \approx 2.7\times10^{-4}$ at 13.6 eV
   ($C_{\rm ext} = 1.68\times10^{-21}$ cm$^2$/H from
   `SEDust/data/astrodust/sedust_astrodust.h5`, albedo 0.15), so scattering
   off the clump faces is negligible too.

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

`emis_output` is on in the four inputs (`<run>_emis.h5`); turning it on
changed no number of the rates files, the line tables or the ledger.
`clump_escape_line_images.png` shows H alpha 6563, H beta 4861, [N II] 6584, [S II]
6716+6731, [O II] 3726+3729 and [O III] 5007 of the four runs seen along +z,
and `clump_escape_line_ratio_maps.png` the ratios [N II]/H alpha, [S II]/H alpha,
[O III]/H beta, [O II]/H beta and [S II] 6716/6731 (`mask_frac` = 1e-3).

![line images](clump_escape_line_images.png)
![line ratios](clump_escape_line_ratio_maps.png)

Every clump is mostly neutral in its one zone (x_HII <= 0.085; about 98% at
the 3000 K floor), and the light is that of this cold, partly ionized mixture:
[S II]/H alpha = 0.53, 0.67, 0.87 in the image totals for f_cov = 0.3, 1, 3,
while [N II]/H alpha is 4e-4 in the median pixel and [O III]/H beta about
1e-10. The forbidden lines come from the clumps within 1.2 pc of the star
(95-99% of [N II]), still mostly neutral but at 4600-5700 K. A resolved clump
would emit them from an ionized skin at about 8000 K; the single zone loses
that skin and overstates [S II], so these ratios are an artifact of the
one-zone clump. The images of `fcov1_dust` are intrinsic too: the grains act
on the ionizing photons but no extinction is applied to the lines, which is a
limit of these images for the dusty run.

## Radial profiles about the star

The clumps lie isotropically about the star, so the runs are symmetric about it
in the mean. `clump_escape_projected_profiles.png` shows the annulus-mean
intensity of the six lines and the five ratios against projected radius (seen
along +z), `clump_escape_radial_profiles.png` the shell means of x_HII,
x_HeII, T_e (also H alpha weighted), n_e, the gas fraction and the line
emissivities, 60 bins from 0 to 4 pc for the four runs.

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
luminosities of the run to within 4.4e-16, and the uniform-sphere checks (analytic
projected profile and shells to 4e-16, the intensity in erg s^-1 cm^-2 sr^-1
to 8e-14, Monte Carlo references within 2.1 sigma) are in the notebook. The
lines are the intrinsic emission.

![projected profiles](clump_escape_projected_profiles.png)
![shell profiles](clump_escape_radial_profiles.png)

No shell is ionized: the shell mean x_HII is 0.078-0.085 in the innermost
clumps (0.55 pc) and falls outward, and T_e falls from 5300-5700 K to the 3000
K floor by 1.4 pc in every run. The forbidden lines come from the inner 1 pc
(projected half-light radius 0.50-0.64 pc for [N II], [O II], [O III]) while H
alpha comes from the whole shell (1.61, 1.34, 0.98 pc for f_cov = 0.3, 1, 3:
with more gas the outer clumps receive fewer photons). [S II]/H alpha has a
minimum (0.22-0.28) near 1.4 pc and rises outward as x_HII keeps falling, to
0.99 at 3 pc for f_cov = 3; [S II] 6716/6731 rises from 0.90 to 1.16-1.27 as
n_e falls. The dusty run has cooler inner clumps (5324 against 5693 K) and
lower inner forbidden ratios. As in the line maps, these ratios belong to the
one-zone clump without its ionized skin.

## Limits of the single-zone clump (what the numbers above leave out)

A real clump of this kind would have a thin ionized skin on the face toward the
star and a neutral core. Its column is $N_{\rm skin} = F/(\alpha_B n_{\rm H})
\approx 6\times10^{19}$ cm$^{-2}$ at the inner edge ($F = Q/4\pi d^2$,
$d = 0.65$ pc, $T = 8000$ K), i.e. about 1% of the clump radius. One zone
cannot form it:

* **Absorbed photons and $f_{\rm star}$: unaffected.** The clump is opaque
  either way, and the number of absorbed stellar photons is fixed by the
  geometry. The photon budget closes: the ledger residual is $\le 2.2\times10^{-16}$ in the
  dust-free runs. With dust scattering it is Monte Carlo noise, $\le 1.2\times10^{-6}$ in
  the 13.6-100 eV channels.
* **Diffuse escape: missed.** In a skin, the Lyman-continuum recombinations
  ($\alpha_1/\alpha_A = 0.38$ at 8000 K, Hui and Gnedin 1997 fits as coded in
  `src/recomb_mod.f90`) are made next to the surface. About half head back into
  the cavity, and of those about the uncovered fraction escapes. With one
  generation of reprocessing this adds 0.035, 0.040 and 0.0034 to $f_{\rm esc}$,
  or 5%, 12% and 18% of $f_{\rm star}$ at $f_{\rm cov}$ = 0.3, 1, 3
  (`skin_escape_estimate`). This is an order-of-magnitude estimate, not
  computed by a code. The single zone gives $\le 5.3\times10^{-6}$ instead, so
  the total escape of this example is underestimated by about that amount,
  and the relative error grows with $f_{\rm cov}$.
* **Dust in the skin: missed.** Across the skin of the nearest clump
  $\tau_{\rm d} = C_{\rm ext}N_{\rm skin} \approx 0.1$ at 13.6 eV (less farther
  out, $\propto d^{-2}$). Resolved grains would absorb of order 10% of the
  stellar photons a near clump takes and reduce its skin emission. The single
  zone gives $4\times10^{-4}$.
* **State of the zone: an average with no physical counterpart.** $T_e$ sits at
  the floor `te_min` = 3000 K in 316/324, 1052/1081 and 3176/3244 clumps (a
  dilute mean heating against metal cooling at $n_{\rm H} = 10^4$ cm$^{-3}$).
  The skin would be at about 8000 K and the core cold, so the clumps' line
  emission is not meaningful here. The escape fractions do not depend on it.
