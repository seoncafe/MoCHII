# clump_bipolar: clumps in a bicone against an isotropic population

A central blackbody star ($T_\star = 4\times10^4$ K, $3\times10^{38}$ erg/s in
13.6-100 eV, $Q = 1.005\times10^{49}$ s$^{-1}$) and 400 non-overlapping clumps of
radius 0.15 pc and $n_{\rm H} = 10^4$ cm$^{-3}$ between 0.5 and 4 pc, placed by
random sequential addition (RSA):

* `bipolar.in`: wholly inside a bicone of half-opening 40 deg about $\pm z$
  (`cone_opening = 40`);
* `isotropic.in`: the same count, radius and density over the whole sphere.

Both runs use H, He, C, N, O, Ne, S, `solve_te`, the transported diffuse field,
no dust, $2^{19}$ stellar packets and Sobol launch. Every clump keeps a neutral
core (picket-fence limit: a stellar photon escapes only along a radial line
that meets no clump). After convergence a peel-off pass images the ionizing
band toward the pole ($+z$, observer 1) and the equator ($+x$, observer 2).
`emis_output` writes the line emissivities of every clump (H$\beta$ and the
other lines of the line images below).

## Files

| file | content |
|---|---|
| `bipolar.in`, `isotropic.in` | the two populations, with peel-off toward the pole and the equator |
| `bipolar_directions.in`, `isotropic_directions.in` | escape along 162 directions: the converged state read back (`restart_file`, `gas_niter = 0`); 162 observers (18 values of $\cos\theta$ uniform in $(-1,1)$ times 9 azimuths) each peel a 3 x 3 image of $10^{-4}$ deg pixels centered on the star, with `save_direc0` |
| `clump_bipolar_analysis.py` | reads the ledger, the images, the emissivities and the populations; uncovered sky by polar angle; H$\beta$ projection |
| `plot_clump_bipolar.py` | prints the tables, writes `clump_bipolar_images.png`, `clump_bipolar_escape.png`, `clump_bipolar_line_images.png`, `clump_bipolar_line_ratio_maps.png`, and the radial profiles of the isotropic run `clump_bipolar_projected_profiles.png` and `clump_bipolar_radial_profiles.png` (same functions as the notebook, which writes the same files) |
| `clump_bipolar.ipynb` | tables, figures, interpretation, saved executed; executing it writes every PNG of this directory |
| `run.sh` | the four runs (8 MPI tasks each, logs `<run>.log`), the figures, the notebook |

## What the code can image (checked in the source)

* **Code images.** `ion_peel` writes `direct_ion`/`scatt_ion` (and `_fuv`),
  with `save_direc0` also `direc0_*`, for each observer (`_obs<k>`) in the
  ionizing and FUV bands (`src/define.f90`; User Guide, peel-off imaging).
  There is no line peel-off.
* **No dust.** Here `scatt_*` is zero. The ionizing image holds the star
  (one pixel) and the recombination continuum that escapes from the clumps.
* **H$\beta$ images.** These are projections of the code's clump
  emissivities (`<run>_emis.h5`, block `h`, 4861 A): each clump is a uniform
  sphere of surface brightness $j/4\pi$ times the chord. This is exact for an
  optically thin line without dust. They are made with `EmisData.line_map`
  (`tools/python/mochii_output.py`), which samples each sphere finer than a
  pixel and conserves its luminosity: the maps sum back to $L({\rm H}\beta)$
  of the emissivities to $10^{-14}$.
* **Escape along a direction.** The code has no direct output of it. The
  directions run measures it: direct/direc0 of the central pixel is the
  stellar transmission $e^{-\tau}$ along the line to each observer.

## Measurements (2026-12-05, 8 MPI tasks per run)

| run | $\sum\Omega_i/4\pi$ | $f_{\rm star}$ (MoCHII ledger) | uncovered sky (realized) | $e^{-\sum\Omega/4\pi}$ | $f_{\rm dif}$ | iterations | wall [s] |
|---|---|---|---|---|---|---|---|
| bipolar | 0.3352 | 0.82593 | 0.82597 | 0.7152 | 1.5e-6 | 20 | 75 |
| isotropic | 0.3745 | 0.68466 | 0.68461 | 0.6876 | 3.7e-6 | 18 | 76 |

$f_{\rm star}$ is escaped/emitted of the `star` row in the last `LEDGER:` block
of `<run>.log` (`[imaging pass (peel-off)]`). The uncovered sky is the exact
cone test on $2\times10^6$ Fibonacci directions. `F_VOL` = 0.0211 for both (of
the whole shell). Both runs converged (`conv_crit = 'vol'`). The two
directions runs took 81 and 82 s. Every run launches $2^{19}$ stellar packets and,
in every pass, as many diffuse packets (`diffuse field: ... 524288 packets` in
the log), with the Sobol scramble `qmc_seed` = 12345 stated in the input.

**Escape by polar angle (uncovered sky, 18 equal-solid-angle bins of
$\cos\theta$ from $-1$ to $1$):**

* bipolar: 0.125 0.377 0.994 1.000 (x12) 0.990 0.243 0.138
* isotropic: 0.714 0.750 0.701 0.626 0.717 0.825 0.760 0.728 0.739 0.696 0.655
  0.679 0.656 0.564 0.633 0.639 0.738 0.502

**162 directions.** The code's transmission is $> 0.99999$ in every direction
that the cone test finds free and $< 2\times10^{-13}$ in every covered one, with
no mismatch: 131/162 free (bipolar) and 105/162 (isotropic). The small
departure from 1 is diffuse light in the central pixel, attenuated in `direct`
and not in `direc0`.

**Apparent ionizing luminosity** $4\pi D^2\!\int\! I\,d\Omega/L_\star$ of the
images:

| run | pole (clumps on the line) | equator (clumps on the line) |
|---|---|---|
| bipolar | 5.6e-7 (3) | 1.0000013 (0) |
| isotropic | 2.9e-6 (1) | 1.0000030 (0) |

Toward a free direction the image is the star plus $< 4\times10^{-6}$ of
escaping recombination continuum. Toward a covered one it is that continuum
alone.

$L({\rm H}\beta)$ from the emissivities: $8.54\times10^{35}$ (bipolar) and
$1.547\times10^{36}$ erg/s (isotropic). Their ratio, 0.552, follows the
absorbed stellar photons, $(1-0.826)/(1-0.685) = 0.552$. The H$\beta$
luminosity counts the photons the clumps absorb.

## Interpretation

1. **The escape is anisotropic, and the code reproduces it exactly in the
   picket-fence limit.** Outside the bicone every direction is free (the
   clumps lie wholly inside it). Inside, the uncovered sky falls to 0.12-0.38
   toward the poles. The whole-sky $f_{\rm star}$ equals the uncovered sky to
   $5\times10^{-5}$ in both runs. Along each of the 162 sampled directions the
   peel-off transmission agrees with the cone test.
2. **Concentrating the same clumps raises the total escape:** 0.826 against
   0.685. They cover at most the bicone's share of the sky, $1-\cos 40^\circ =
   0.234$. Inside it the uncovered fraction is $(0.826-0.766)/0.234 = 0.256$,
   higher than $e^{-\sum\Omega/(4\pi\,0.234)} = 0.239$. Since every clump must
   fit wholly inside the cone, the covering thins toward the cone wall, and
   that nonuniformity raises the free fraction.
3. **$\sum\Omega_i/4\pi$ is smaller in the bicone** (0.335 against 0.375) for
   the same count: the mean $1/d^2$ of the centers is 0.149 against 0.166
   pc$^{-2}$. A clump near the star subtends a larger angle, so it fits
   wholly inside the cone in a smaller part of the cone. The placement
   therefore rejects more near clumps and shifts the population outward.
4. **The images.** Toward the equator the bicone shows two fans of clumps in
   H$\beta$ and the bright star in the ionizing band. Toward the pole the star
   is hidden behind three clumps, and only the faint escaping recombination
   continuum of the lit clump faces remains ($6\times10^{-7}$ of the star).
   The ionizing images are Monte Carlo sparse because so little continuum
   escapes the single zones.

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

`clump_bipolar_line_images.png` shows H alpha 6563, H beta 4861, [N II] 6584, [S II]
6716+6731, [O II] 3726+3729 and [O III] 5007 of both runs seen along +x (the
equator, the cone axis vertical), and `clump_bipolar_line_ratio_maps.png` the five
ratios (`mask_frac` = 1e-3). The H beta images of `clump_bipolar_images.png`
use the same projection.

![line images](clump_bipolar_line_images.png)
![line ratios](clump_bipolar_line_ratio_maps.png)

No clump is ionized through (x_HII <= 0.078; 98% at the 3000 K floor). In the
bicone run the 8 clumps within 1.2 pc of the star emit 97% of the [N II] and
25% of the H alpha: they are warmer (up to 5550 K). The other clumps give [S
II]/H alpha = 0.62 (bicone) and 0.55 (isotropic) in the image totals and [N
II]/H alpha about 4e-4 in the median pixel; [S II] 6716/6731 = 1.18 and 1.14
is the one-zone density (about 430 cm^-3). As in `clump_escape`, these are the
ratios of a cold, mostly neutral single zone, which loses the forbidden lines
of the ionized skins and overstates [S II]; they describe the model, not a
bipolar flow.

## Radial profiles about the star (isotropic run)

Only the isotropic run has profiles: the bicone is not symmetric about the
star, so an average over the azimuth or over shells would mix the cones with
the empty equatorial zone. `clump_bipolar_projected_profiles.png` (seen along
+x) and `clump_bipolar_radial_profiles.png` are drawn as in `clump_escape`, 60
bins from 0 to 4 pc.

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
luminosities of the run to within 2.2e-16, and the uniform-sphere checks (analytic
projected profile and shells to 4e-16, the intensity in erg s^-1 cm^-2 sr^-1
to 8e-14, Monte Carlo references within 2.1 sigma) are in the notebook. The
lines are the intrinsic emission.

![projected profiles](clump_bipolar_projected_profiles.png)
![shell profiles](clump_bipolar_radial_profiles.png)

The isotropic run behaves like the clump_escape runs: x_HII = 0.078 at 0.55 pc
and 0.011 at 3 pc, T_e at the 3000 K floor beyond 1.4 pc, a projected
half-light radius of 0.70-0.71 pc for [N II], [O II], [O III] and 0.99 pc for
[S II] against 1.61 pc for H alpha, a [S II]/H alpha minimum of 0.24 near 1.4
pc rising to 0.46 at 3 pc, and [S II] 6716/6731 from 0.92 to 1.17 as n_e falls
from 808 to 119 cm^-3.

## Limits

* **Single zones.** Each clump is one uniform zone that stays neutral on
  average ($x_{\rm HII} \le 0.078$; $T_e$ at the 3000 K floor in 98% and 97% of
  the clumps). The H$\beta$ surface brightness
  is spread over the whole projected disk of a clump, whereas a resolved
  clump would emit it from a thin ionized skin on the face toward the star.
  The total follows the absorbed photons, but the H$\beta$ photons for each
  recombination are taken at the floor $T_e$ rather than at the about 8000 K
  of a real skin (a weak dependence on $T_e$, not quantified here).
* **Diffuse escape.** For the same reason the escaping recombination
  continuum ($f_{\rm dif} \sim 10^{-6}$) is far below what resolved skins
  would send back into the cavity (about 5-20% of $f_{\rm star}$ for opaque
  clumps; see `examples/clump_escape`).
* **No dust,** so neither the line images nor the escape include extinction or
  scattering.
