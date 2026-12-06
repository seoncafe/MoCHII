# clump_external: clumps lit by an isotropic external field

There is no star. An isotropic ionizing field (band-integrated mean intensity
$J = 5\times10^{-3}$ erg s$^{-1}$ cm$^{-2}$ sr$^{-1}$, a $4\times10^4$ K blackbody
shape in 13.6-100 eV, mean photon energy 18.63 eV) enters through the sphere
$r = 4$ pc (`nsource = 0`, `ext_geometry = 'sph'`). It falls on 1067
non-overlapping clumps of radius 0.2 pc and $n_{\rm H} = 100$ cm$^{-3}$, placed
by random sequential addition over the whole sphere (`clump_f_cov = 2`,
`F_VOL` = 0.133). The run uses H, He, C, N, O, Ne, S, `solve_te`
(`te_min` = 1000 K), the transported diffuse field, no dust, $2^{20}$ packets
of the external field and as many diffuse packets, and Sobol launch
(`qmc_seed` = 12345).

In vacuum a clump would receive $\pi J_N\,4\pi r^2 = 2.52\times10^{45}$
photons/s ($J_N = J/\langle h\nu\rangle$). That is 0.75 of what it can
recombine in case B at 8000 K ($3.37\times10^{45}$ s$^{-1}$ with $n_e = 1.1
n_{\rm H}$), so a clump absorbs nearly every photon that reaches it and stays
partly neutral. The outer clumps shade the inner ones.

## Files

| file | content |
|---|---|
| `external.in` | the run |
| `clump_external_analysis.py` | reads the rates file and the ledger, computes the transmission of the field to every clump from the realized population and the photoionization balance |
| `plot_clump_external.py` | prints the summary, writes `clump_external.png`, `clump_external_line_images.png`, `clump_external_line_ratio_maps.png`, and the radial profiles `clump_external_projected_profiles.png` and `clump_external_radial_profiles.png` (same functions as the notebook, which writes the same files); caches the transmission in `transmission_table.npz` |
| `clump_external.ipynb` | summary, figures, interpretation, saved executed; executing it writes every PNG of this directory |
| `run.sh` | the run (8 MPI tasks, log `external.log`), the figure, the notebook |

## What is measured

* **Code.** `external_rates.h5` gives `x_HII`, `T_e`, `n_e`, ... of every
  clump. With `absorption_ledger`, `Ledger_H0` gives the H$^0$
  photoionizations of each clump [s$^{-1}$]: row 0 from the external field
  (the band packets carry source channel 0), rows 1-8 from the diffuse
  channels.
* **Transmission $T$ of the field to clump $i$, from the realized population**
  (`transmission_table`). Points are drawn uniformly on the surface of clump
  $i$, arrival directions cosine-weighted about the outward normal, energies
  from the photon spectrum of the field (1500 rays per clump). Each ray is
  traced back to $r = 4$ pc through the other clumps.
  * $T_{\rm geo}$: the share of rays that meet no other clump.
  * $T$: the mean of $e^{-\tau_{\rm block}}$, with the H$^0$, He$^0$ and
    He$^+$ optical depth of the blocking clumps in the code's final state.
  * Estimated external-field H$^0$ photoionizations:
    $A_{\rm dir} = \pi J_N 4\pi r^2\,\langle e^{-\tau_{\rm block}}
    (1-e^{-\tau_i})\,\tau_{{\rm H},i}/\tau_i\rangle$, with $\tau_i$ along the
    chord $2r\,(\hat k\cdot\hat n)$ through clump $i$. Cross sections are as
    in `src/photo_xsec.f90`: exact hydrogenic for H$^0$ and He$^+$, and the
    Verner et al. (1996) fit with the parameters coded there for He$^0$.
* **Photoionization balance of one opaque zone (case B).**
  $\alpha_B(T_e)\,(x n_{\rm H} + n_{e,\rm other})\,x\,n_{\rm H} V = $ supply.
  $\alpha_B$ is the Hui and Gnedin (1997) fit as coded in `src/recomb_mod.f90`.
  The supply is either $A_{\rm dir}$ of each clump (with its own $T_e$), or
  $\pi J_N 4\pi r^2\,T\,a$ along a curve, with $a = 0.942$ the median share of
  the entering photons absorbed by H$^0$ and the median $T_e$.

## Measurements (2026-12-05, 8 MPI tasks)

Converged after 30 iterations (`conv_crit = 'vol'`). Wall time 105 s, of which
67 s is the setup before the first transport pass. Of the photons entering
the sphere ($1.007\times10^{48}$ s$^{-1}$), the final-pass ledger has H$^0$
absorb 0.814, He$^0$ 0.052, and 0.133 escape.

| quantity | value |
|---|---|
| transmission $T$ of the clumps | 0.074 - 0.633 |
| $\max|T_{\rm geo} - T|$ | $3.4\times10^{-3}$ (the blocking clumps are opaque: `Tau_LyEdge` $\ge 222$) |
| $x_{\rm HII}$ of the clumps | 0.236 - 0.715 |
| $T_e$ (5/50/95%) | 7143 / 7918 / 8402 K |
| correlation of $x_{\rm HII}$ with $T$ / with the center distance | 0.990 / 0.940 |
| external-field H$^0$ photoionizations, estimate / MoCHII: total | 1.0006 |
| the same, clump by clump (5/50/95%) | 0.915 / 0.999 / 1.099 |
| diffuse / external H$^0$ photoionizations (MoCHII, all clumps) | 0.662 |
| of which channel `dif1` (H continuum, own and neighbors; median) | 0.605 of the external |
| $x_{\rm HII}$ from the case-B balance with $A_{\rm dir}$ / MoCHII (5/50/95%) | 0.928 / 0.969 / 1.018 |
| all H$^0$ photoionizations / $\alpha_A n_e n_p V$ (HG97 fit) (5/50/95%) | 0.9665 / 0.9669 / 0.9676 |

## Interpretation

1. **Shading sets the ionization.** $x_{\rm HII}$ follows the transmission $T$
   of the field much more tightly than the distance from the center
   (correlation 0.990 against 0.940). At a given distance a clump with more
   neighbors between it and the boundary is less ionized. Even the outermost
   clumps receive only 0.63 of the field, because half of their sky looks
   inward through the cloud.
2. **The code's shading matches the realized geometry.** The external-field
   photoionizations that the ray tracing of the realized population predicts
   agree with the code's ledger to 0.06% in total. The clump-to-clump scatter
   is $\pm 9\%$ (5-95%), the Monte Carlo noise of both: 1500 rays per clump
   give 8% at $T = 0.1$ and 3% at $T = 0.5$, and the scatter grows toward
   small $T$ as expected.
3. **The photoionization balance reproduces $x_{\rm HII}(T)$.** A zone that
   absorbs what reaches it and recombines in case B gives $x \propto \sqrt{T}$
   at small $x$. With the estimated supply and each clump's own $T_e$ it gives
   0.969 of the code's $x_{\rm HII}$ (median). The remaining 3% has two
   sources. (i) The HG97 coefficients against the code's `detailed_balance`
   rates: all the code's photoionizations equal 0.967 of $\alpha_A n_e n_p V$
   with HG97 $\alpha_A$, constant to $\pm0.001$ over the clumps. So HG97
   recombines about 3% faster than the code, which lowers the estimated $x$
   by about 1.7%. (ii) The diffuse photons from the neighbors, a few percent
   of the supply. The 0.66 diffuse share in the ledger is mostly a clump's
   own recombination photons, which case B already counts.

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

`emis_output` is on in the input (`external_emis.h5`); turning it on changed
no number of the rates file, the line table or the ledger.
`clump_external_line_images.png` shows H alpha 6563, H beta 4861, [N II] 6584, [S
II] 6716+6731, [O II] 3726+3729 and [O III] 5007 seen along +z, and
`clump_external_line_ratio_maps.png` the five ratios (`mask_frac` = 1e-3).

![line images](clump_external_line_images.png)
![line ratios](clump_external_line_ratio_maps.png)

The ratios are nearly uniform: [N II]/H alpha = 0.33-0.45 and [S II]/H alpha =
1.08-1.48 (5-95% of the pixels), [O II]/H beta = 2.9 and [O III]/H beta = 3e-4
in the totals, from partly ionized single zones at about 8000 K. [O III] marks
the shading: from the clumps at 3.2-4 pc to those inside 1.5 pc the mean H
alpha emissivity falls by 4.3 and [O III] by 116, because the outer clumps
filter the field at the 35.1 eV that make O2+. [S II]/H alpha > 1 is the
single-zone artifact of the Limits below (S+, H+ and H0 in one state). [S II]
6716/6731 = 1.35-1.41 is near the low-density limit, as expected for n_e of
about 56 cm^-3.

## Radial profiles about the center

The field enters isotropically through r = 4 pc and the clumps fill the sphere
at random, so the run is symmetric about the center in the mean.
`clump_external_projected_profiles.png` (seen along +z) and
`clump_external_radial_profiles.png` are drawn as in `clump_escape`, 60 bins
from 0 to 4 pc; the shell panels add the shell mean of the transmission T of
the field to each clump (`transmission_table.npz`), averaged like the state.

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

![projected profiles](clump_external_projected_profiles.png)
![shell profiles](clump_external_radial_profiles.png)

The cloud is ionized from outside: the shell mean x_HII rises from 0.26 at 0.5
pc to 0.67 at 3.8 pc together with T (0.094 to 0.555), T_e (6960 to 8370 K) and
n_e (27 to 70 cm^-3), and the profiles are nearly flat inside 1 pc (T about
0.1). The projected half-light radius is 2.59-2.81 pc for H alpha, H beta, [N
II], [S II], [O II] and 3.03 pc for [O III], the line that needs the least
filtered field. The ratios change little: from 1 to 3.8 pc [N II]/H alpha goes
from 0.36 to 0.45 and [O II]/H beta from 2.35 to 3.61, [S II]/H alpha falls
from 1.37 to 1.09, and [S II] 6716/6731 stays at 1.35-1.39.

## Limits of the single-zone clump

An externally lit clump would have an ionized skin all around and a neutral
core. In plane-parallel terms the skin depth is $\pi J_N T/(\alpha_B n_e
n_{\rm H}) \approx 0.050\,T$ pc, 2-16% of the radius for $T$ = 0.07-0.63. The
one zone instead spreads the same number of recombinations over the whole
clump:

* **Mean $x_{\rm HII}$: overestimated.** The total recombination rate (=
  absorbed photons) is conserved. But in one zone it is $\propto x^2$, so $x
  = \sqrt{S T a/C}$. A resolved clump with a fully ionized skin would have an
  ionized volume fraction $\approx S T a/C$ ($C$ the case-B capacity), so its
  volume-averaged $x_{\rm HII}$ is about the square of the single-zone value:
  about 0.5 instead of 0.71 for the least shaded clumps, 0.06 instead of 0.24
  for the most shaded.
* **Diffuse exchange: underestimated.** A skin would send about half of its
  Lyman-continuum recombination photons outward to the neighbors. The single
  zone reabsorbs most of its own (the `dif1` photoionizations, mostly a
  clump's own photons, are 0.605 of the external supply), so the diffuse coupling between clumps (a few
  percent of the supply here) is underestimated.
* **Temperature and lines.** The skin would be hot and the core cold, while
  the one zone has $T_e$ = 7140-8400 K (5-95%) throughout, so line ratios are averages
  over structure the model lacks. The external photoionizations, which are set
  by the geometry and by the clumps being opaque, are not affected.
