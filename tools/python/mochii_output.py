"""Readers for MoCHII output files and 2D map making.

Covers the HDF5/FITS section files written by MoCHII (the '<base>_rates'
and '<base>_emis' files share the same layout: one section for each
EXTNAME, keywords as attributes) and the text outputs (_lines.txt,
_nebcont.txt, _dustir.txt, _dustsed.txt).

Notebook / script use — import and plot directly:

    import sys; sys.path.insert(0, ".../MoCHII/tools/python")
    from mochii_output import EmisData
    d = EmisData("smoke_emis_emis.h5")
    d.info()                               # blocks, fields, line count
    d.line_list()                          # every line: (block, wl[A])
    img, ext = d.line_map("o_3", 5007.0, axis="z", npix=512)
    img, ext = d.line_map("h", 4861.0)     # SH95 H I lines: block "h"
    img, ext = d.field_map("T_e", weight="EM")
    fig, ax = d.plot_line("o_3", 5007.0, log=True)      # ready-made figure
    fig, ax = d.plot_line("h", 6563.0, unit="intensity", photons=True)
    fig, ax = d.plot_field("T_e", weight="EM")

Maps are flux-conserving: each leaf's luminosity (emissivity x volume)
is spread over its projected footprint on the pixel grid (exact area overlap
for a cube, the sphere's chord length sampled finer than a pixel for a
clump, normalized to the leaf total), then divided by the pixel area.

Media.  A file carries the medium in the keyword GRIDTYPE ('car', 'amr' or
'clump'); a file without it is a cube file.  A cube leaf of LeafSize s has
the volume (s DIST_CM)^3; a clump (GRIDTYPE = 'clump') is a sphere of
diameter s, volume (pi/6)(s DIST_CM)^3.  Volumes, luminosities and the
cutout mask follow the medium.  The projected maps (line, field, column
and tau maps) project a cube leaf as a square and a clump as a uniform
sphere (column 2 sqrt(R^2 - b^2)), both conserving the leaf total; the
slices paint leaves as cubes and stop with a message for a clump file.
unit='flux' gives surface brightness [erg/s/cm^2];
unit='intensity' gives specific intensity [erg/s/cm^2/sr] (= flux/4pi,
isotropic emission, optically thin).  Field maps are line-of-sight
weighted averages (weight = 'EM' n_e^2, 'ne', 'nH', or 'V').

Command line:
    python3 mochii_output.py <base>_emis.h5 --line o_3 5007 --npix 512
    python3 mochii_output.py <base>_emis.h5 --field T_e --weight EM
"""

import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from leaf_field import leaf_slice, leaf_slice_nn, plot_slice, leaf_box_mask

HC_ERG_A = 1.9864458571489287e-08     # h*c [erg Angstrom]

# Line-center absorption (He I 10833 diagnostic): the Doppler line-center
# opacity is kappa_0 = sqrt(pi) e^2/(m_e c) f (lambda/b) n_l, with the classical
# integrated cross section pi e^2/(m_e c) = 0.02654 cm^2 Hz divided by
# sqrt(pi) b for the Gaussian peak.  Constants below in CGS (e, m_e, c) and the
# He atomic mass; kB for the Doppler b-parameter.
SQRTPI_E2_MEC = 1.4973641488e-02      # sqrt(pi) e^2/(m_e c) [cm^2 Hz]
M_HE_G = 6.646477e-24                 # He atomic mass [g] (4.002602 amu)
KB_CGS = 1.380649e-16                 # Boltzmann [erg/K]


# ---------------------------------------------------------------------------
# low-level: read every section of a MoCHII HDF5/FITS file
# ---------------------------------------------------------------------------
def read_sections(fname):
    """Return {section_name: {'data': ndarray, 'attrs': {key: value}}}.

    Works for both backends: HDF5 (groups '/<EXTNAME>/data' with the
    keywords as group attributes) and FITS (image HDUs with EXTNAME).
    Array axis order is as stored; use the nleaf axis to orient.
    """
    out = {}
    if fname.endswith((".h5", ".hdf5")):
        import h5py
        with h5py.File(fname, "r") as f:
            for name, grp in f.items():
                attrs = {}
                for k, v in grp.attrs.items():
                    a = np.asarray(v).ravel()
                    attrs[k] = a[0] if a.size == 1 else a
                data = grp["data"][:] if "data" in grp else None
                out[name] = {"data": data, "attrs": attrs}
    else:
        from astropy.io import fits
        with fits.open(fname) as hdul:
            for hdu in hdul:
                if hdu.data is None:
                    continue
                name = hdu.header.get("EXTNAME", f"hdu{hdul.index(hdu)}")
                out[name] = {"data": np.asarray(hdu.data),
                             "attrs": dict(hdu.header)}
    return out


def file_keyword(sec, key, default=None):
    """Value of a header keyword wherever the file carries it.

    The writers put the medium keywords (GRIDTYPE, DIST_CM and the clump
    keywords) on different sections: the first image of '<base>_rates',
    LeafXYZ of '<base>_emis' and '<base>_dustemis', n_2s3 of
    '<base>_heimeta'.  Returns ``default`` when no section has ``key``.
    """
    for s in sec.values():
        if key in s["attrs"]:
            v = s["attrs"][key]
            if isinstance(v, (bytes, np.bytes_)):
                v = v.decode()
            return v.strip() if isinstance(v, str) else v
    return default


def grid_type(sec):
    """The medium of a file: GRIDTYPE, or 'car' (cubes) when it is absent."""
    return str(file_keyword(sec, "GRIDTYPE", "car")).lower()


def leaf_volume_cm3(size, dist_cm, medium):
    """Leaf volumes [cm^3] from LeafSize [code units] and DIST_CM [cm].

    Cube leaf (GRIDTYPE 'car', 'amr', or absent): (size DIST_CM)^3.
    Clump (GRIDTYPE 'clump'): a sphere of diameter size,
    (pi/6)(size DIST_CM)^3.
    """
    v = (np.asarray(size, float) * dist_cm)**3
    if medium == "clump":
        v = (np.pi / 6.0) * v
    return v


def refuse_clump_medium(obj, what):
    """Stop a routine that paints leaves as cubes on a clump-medium file."""
    if getattr(obj, "grid_type", "car") == "clump":
        raise NotImplementedError(
            f"{obj.fname}: GRIDTYPE = 'clump' (spherical clumps); {what} "
            "paints leaves as cubes and does not support the clump medium")


def read_lines_table(fname):
    """Parse '<base>_lines.txt' -> list of dicts (elem, stage, wl, L, ratio)."""
    rows = []
    with open(fname) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            t = ln.split()
            rows.append(dict(elem=t[0], stage=int(t[1]), wl=float(t[2]),
                             L=float(t[3]), ratio=float(t[4]),
                             label=t[5] if len(t) > 5 else ""))
    return rows


def read_spectrum(fname):
    """2-column text spectra (_nebcont/_dustir/_dustsed): (x, y) arrays."""
    return np.loadtxt(fname, unpack=True)


def _section_names(fname):
    """List the section / EXTNAME names of a MoCHII file without loading the
    array data (a cheap way to tell an emissivity file from a rates file)."""
    if fname.endswith((".h5", ".hdf5")):
        import h5py
        with h5py.File(fname, "r") as f:
            return list(f.keys())
    from astropy.io import fits
    with fits.open(fname) as hdul:
        return [h.header.get("EXTNAME", "") for h in hdul]


# ---------------------------------------------------------------------------
# planar slices / cutouts over the leaf cells (shared by the file readers)
# ---------------------------------------------------------------------------
class _LeafSliceable:
    """Slice and cutout helpers over the leaf cells.

    A subclass must set ``self.xyz`` (3, nleaf; code units), ``self.fields``
    (name -> 1D leaf array) and ``self.grid_type`` (GRIDTYPE), and may set
    ``self.size`` (the full cell width, or the clump diameter; None when
    unknown, which makes the slice fall back to a nearest-leaf lookup).
    Slices paint cubes and are refused for a clump medium; the cutout mask
    handles both shapes.  A slice is the cell value AT a plane (from leaf_field.leaf_slice),
    distinct from the line-of-sight projection maps.
    """

    # usetex-safe color-bar labels for the common scalar fields
    _CBAR = {
        "T_e":    r"$T_e$ [K]",
        "n_e":    r"$n_e$ [cm$^{-3}$]",
        "n_H":    r"$n_H$ [cm$^{-3}$]",
        "x_HI":   r"$x_{\rm HI}$",
        "x_HII":  r"$x_{\rm HII}$",
        "x_HeIII": r"$x_{\rm HeIII}$",
        "T_dust": r"$T_{\rm dust}$ [K]",
    }

    @property
    def _half(self):
        """Leaf half-size array (0.5 * full width), or None when unknown."""
        size = getattr(self, "size", None)
        if size is None:
            return None
        return 0.5 * np.asarray(size, float).ravel()

    def _cbar_label(self, name):
        return self._CBAR.get(name, name.replace("_", r"\_"))

    def slice_field(self, name, axis="z", coord=0.0, npix=512, bounds=None):
        """True planar slice of a scalar leaf field: the cell value at the plane.

        Returns (img, extent).  When leaf half-sizes are available the exact
        containing-cell slice (leaf_slice) is used; otherwise a nearest-leaf
        slice (leaf_slice_nn) is used and a one-time note is printed.  Pass
        ``bounds`` = (umin, umax, vmin, vmax) with a ``coord`` inside the box
        to render a cutout.
        """
        refuse_clump_medium(self, "slice_field")
        value = np.asarray(self.fields[name], float)
        if value.ndim != 1:
            raise ValueError(f"'{name}' is not a scalar leaf field")
        half = self._half
        if half is not None:
            return leaf_slice(self.xyz[0], self.xyz[1], self.xyz[2], half,
                              value, axis=axis, coord=coord, bounds=bounds,
                              npix=npix)
        if not getattr(self, "_nn_noted", False):
            print("note: leaf half-sizes are absent; using a nearest-leaf "
                  "slice (leaf_slice_nn)")
            self._nn_noted = True
        return leaf_slice_nn(self.xyz[0], self.xyz[1], self.xyz[2], value,
                             axis=axis, coord=coord, bounds=bounds, npix=npix)

    def plot_field_slice(self, name, axis="z", coord=0.0, npix=512,
                         bounds=None, log=False, ax=None, cmap="inferno"):
        """Slice a scalar leaf field and draw it; returns (fig, ax)."""
        img, extent = self.slice_field(name, axis=axis, coord=coord,
                                       npix=npix, bounds=bounds)
        title = f"{name} slice {axis}={coord:g}".replace("_", r"\_")
        return plot_slice(img, extent, ax=ax, log=log, cmap=cmap,
                          cbar_label=self._cbar_label(name), title=title,
                          axis=axis)

    def cutout_mask(self, box):
        """Boolean leaf mask, True where a leaf overlaps the axis-aligned box
        (xmin, xmax, ymin, ymax, zmin, zmax).

        A cube leaf overlaps the box when the two boxes overlap; a clump when
        the distance from its center to the box is at most its radius.  A
        cutout FOR PLOTTING is obtained instead by passing ``bounds`` to
        slice_field / plot_field_slice with a ``coord`` inside the box (cube
        media only).
        """
        half = self._half
        h = half if half is not None else 0.0
        if getattr(self, "grid_type", "car") == "clump":
            lo = np.asarray(box[0::2], float)[:, None]
            hi = np.asarray(box[1::2], float)[:, None]
            gap = np.clip(lo - self.xyz, 0.0, None) + np.clip(self.xyz - hi, 0.0, None)
            return np.sum(gap**2, axis=0) <= np.asarray(h, float)**2
        return leaf_box_mask(self.xyz[0], self.xyz[1], self.xyz[2], h, box)


# ---------------------------------------------------------------------------
# line-of-sight projection over the leaf cells (flux-conserving deposit)
# ---------------------------------------------------------------------------
class _LeafProjectable(_LeafSliceable):
    """Flux-conserving projection of a leaf field onto a pixel grid.

    A subclass must set ``self.xyz`` (3, nleaf; code units), ``self.size`` (the
    cube width or clump diameter, 1D), ``self.dist_cm`` (cm per code unit),
    ``self.vol_cm3`` (leaf volume [cm^3]) and ``self.grid_type``.  Each leaf's
    total (value x volume) is spread over its projected footprint and summed
    into the pixels; the sum of the image equals the sum of the leaf totals
    that fall inside the image (``slab`` and ``bounds`` cut it).

    * Cube leaf ('car', 'amr'): a uniform square footprint, deposited with the
      exact area overlap of each pixel.
    * Clump ('clump'): a uniform sphere of radius R projects as the column
      2 sqrt(R^2 - b^2) at the impact parameter b.  The disk is sampled on a
      square grid of cell midpoints, at least 4 cells per pixel and 8 per
      clump diameter, each carrying the chord through the sphere (or the part
      of it inside ``slab``); the weights are normalized by the sum over the
      full chords, so the clump total is conserved exactly however small the
      clump is against a pixel.

    The emissivity maps, ``column_map`` and ``HeiMetaData.tau10833_map`` use
    this deposit.
    """

    def _axes(self, axis):
        ia = "xyz".index(axis)
        iu, iv = [i for i in range(3) if i != ia]
        return ia, iu, iv

    def _grid(self, iu, iv, npix, bounds=None):
        """Square pixel edges: ``bounds`` = (lo, hi) in code units, or the
        box that holds every leaf."""
        if bounds is None:
            h = 0.5 * self.size
            lo = min((self.xyz[iu] - h).min(), (self.xyz[iv] - h).min())
            hi = max((self.xyz[iu] + h).max(), (self.xyz[iv] + h).max())
        else:
            lo, hi = float(bounds[0]), float(bounds[1])
        edges = np.linspace(lo, hi, npix + 1)
        return edges, (lo, hi, lo, hi)

    def _deposit(self, lum, axis, npix, slab, bounds=None):
        """Flux-conserving deposit of leaf totals [any units] onto the image
        grid; returns (sum image, extent, pixel area cm^2).  The sum image
        conserves the input (sum over pixels = sum over the leaves inside the
        image and the slab)."""
        ia, iu, iv = self._axes(axis)
        edges, extent = self._grid(iu, iv, npix, bounds)
        lum = np.asarray(lum, float)
        if self.grid_type == "clump":
            img = self._deposit_spheres(lum, ia, iu, iv, edges, slab)
        else:
            img = self._deposit_cubes(lum, ia, iu, iv, edges, slab)
        apix_cm2 = ((edges[1] - edges[0]) * self.dist_cm)**2
        return img, extent, apix_cm2

    def _deposit_cubes(self, lum, ia, iu, iv, edges, slab):
        npix = len(edges) - 1
        dpix = edges[1] - edges[0]
        img = np.zeros((npix, npix))
        u = self.xyz[iu];  v = self.xyz[iv];  h = 0.5 * self.size
        sel = lum != 0.0
        if slab is not None:
            w = self.xyz[ia]
            sel &= (w + h > slab[0]) & (w - h < slab[1])
        lo = edges[0]
        for il in np.nonzero(sel)[0]:
            L = lum[il]
            if slab is not None:      # partial slab overlap along the LOS
                ov = (min(self.xyz[ia][il] + h[il], slab[1])
                      - max(self.xyz[ia][il] - h[il], slab[0]))
                L = L * ov / (2.0 * h[il])
            i0 = max(int(np.floor((u[il] - h[il] - lo) / dpix)), 0)
            i1 = min(int(np.floor((u[il] + h[il] - lo) / dpix)) + 1, npix)
            j0 = max(int(np.floor((v[il] - h[il] - lo) / dpix)), 0)
            j1 = min(int(np.floor((v[il] + h[il] - lo) / dpix)) + 1, npix)
            if i1 <= i0 or j1 <= j0:
                continue
            # exact 1D overlaps of the leaf footprint with each pixel
            eu = edges[i0:i1 + 1]
            ou = (np.minimum(eu[1:], u[il] + h[il])
                  - np.maximum(eu[:-1], u[il] - h[il])).clip(min=0.0)
            ev = edges[j0:j1 + 1]
            ov2 = (np.minimum(ev[1:], v[il] + h[il])
                   - np.maximum(ev[:-1], v[il] - h[il])).clip(min=0.0)
            frac = np.outer(ou, ov2) / (2.0 * h[il])**2
            img[i0:i1, j0:j1] += L * frac
        return img

    @staticmethod
    def _unit_disk(m):
        """Midpoints of an m x m grid on [-1, 1]^2 inside the unit disk and
        the half chord sqrt(1 - b^2) of the unit sphere there."""
        t = -1.0 + (np.arange(m) + 0.5) * (2.0 / m)
        a, b = np.meshgrid(t, t, indexing="ij")
        q = 1.0 - a**2 - b**2
        k = q > 0.0
        return a[k], b[k], np.sqrt(q[k])

    def _deposit_spheres(self, lum, ia, iu, iv, edges, slab):
        npix = len(edges) - 1
        dpix = edges[1] - edges[0]
        lo = edges[0]
        img = np.zeros(npix * npix)
        R = 0.5 * self.size
        sel = lum != 0.0
        if slab is not None:
            w = self.xyz[ia]
            sel &= (w + R > slab[0]) & (w - R < slab[1])
        idx = np.nonzero(sel)[0]
        if idx.size == 0:
            return img.reshape(npix, npix)
        # samples per clump diameter: >= 4 per pixel, >= 8 per clump
        m_all = np.clip(np.ceil(8.0 * R[idx] / dpix), 8, 4096).astype(int)
        for m in np.unique(m_all):
            da, db, hc = self._unit_disk(m)
            grp = idx[m_all == m]
            nchunk = max(1, int(4.0e6 // da.size))
            for c0 in range(0, grp.size, nchunk):
                g = grp[c0:c0 + nchunk]
                r = R[g][:, None]
                pu = self.xyz[iu][g][:, None] + r * da[None, :]
                pv = self.xyz[iv][g][:, None] + r * db[None, :]
                half = r * hc[None, :]                   # half chord
                full = 2.0 * hc.sum()                     # same for every clump
                if slab is None:
                    wgt = 2.0 * np.broadcast_to(hc, half.shape) / full
                else:
                    pw = self.xyz[ia][g][:, None]
                    ov = (np.minimum(pw + half, slab[1])
                          - np.maximum(pw - half, slab[0])).clip(min=0.0)
                    wgt = ov / (r * full)
                wgt = wgt * lum[g][:, None]
                i = np.floor((pu - lo) / dpix).astype(np.int64)
                j = np.floor((pv - lo) / dpix).astype(np.int64)
                k = (i >= 0) & (i < npix) & (j >= 0) & (j < npix)
                img += np.bincount(i[k] * npix + j[k], weights=wgt[k],
                                   minlength=npix * npix)
        return img.reshape(npix, npix)

    def column_map(self, field, axis="z", npix=256, slab=None, bounds=None):
        """Line-of-sight column density [cm^-2] of a scalar leaf field.

        For a density field n [cm^-3] this returns the projected column
        N = integral n dl [cm^-2]: each leaf's n*V is deposited with exact area
        overlap and divided by the pixel area, so
        ``sum(column * A_pix) = sum(n * V)`` to machine precision (A_pix the
        physical pixel area [cm^2]).  ``slab`` = (lo, hi) restricts the LOS
        integral to a code-unit window along ``axis``; ``bounds`` = (lo, hi)
        fixes the image square in code units.  Returns (image, extent).
        """
        n = np.asarray(self.fields[field], float)
        if n.ndim != 1:
            raise ValueError(f"'{field}' is not a scalar leaf field")
        img, extent, apix = self._deposit(n * self.vol_cm3, axis, npix, slab,
                                          bounds)
        return img / apix, extent


# ---------------------------------------------------------------------------
# the emissivity file
# ---------------------------------------------------------------------------
class EmisData(_LeafProjectable):
    """Leaf emissivities + state from '<base>_emis.h5' (par%emis_output)."""

    def __init__(self, fname):
        sec = read_sections(fname)
        self.fname = fname

        xyz = sec["LeafXYZ"]["data"]
        if xyz.shape[0] != 3:
            xyz = xyz.T
        self.xyz = np.asarray(xyz, dtype=float)      # (3, nleaf), code units
        self.nleaf = self.xyz.shape[1]
        self.size = np.asarray(sec["LeafSize"]["data"], float).ravel()
        self.dist_cm = float(file_keyword(sec, "DIST_CM", 1.0))
        self.grid_type = grid_type(sec)

        self.fields = {}      # state arrays (nleaf,)
        self.emis = {}        # block -> (nl, nleaf) [erg/s/cm^3]
        self.wl = {}          # block -> (nl,) [A]
        for name, s in sec.items():
            if name in ("LeafXYZ", "LeafSize"):
                continue
            data = s["data"]
            if name.startswith("wl_"):
                self.wl[name[3:]] = np.asarray(data, float).ravel()
            elif name.startswith("emis_"):
                em = np.asarray(data, float)
                if em.ndim == 1:
                    em = em[None, :]
                if em.shape[0] == self.nleaf:
                    em = em.T
                self.emis[name[5:]] = em
            else:
                arr = np.asarray(data, float)
                if arr.ndim == 1 and arr.size == self.nleaf:
                    self.fields[name] = arr
                else:                       # x_<el>_stages (nstage, nleaf)
                    if arr.shape[0] == self.nleaf:
                        arr = arr.T
                    self.fields[name] = arr
        self.vol_cm3 = leaf_volume_cm3(self.size, self.dist_cm, self.grid_type)

    def info(self):
        """Print a summary (nice in a notebook)."""
        nlines = sum(len(w) for w in self.wl.values())
        print(f"{self.fname}: {self.nleaf} leaves ({self.grid_type}), "
              f"{len(self.emis)} emissivity blocks, {nlines} lines")
        print("blocks:", ", ".join(sorted(self.emis)))
        print("fields:", ", ".join(sorted(self.fields)))

    def __repr__(self):
        return (f"EmisData('{self.fname}', nleaf={self.nleaf}, "
                f"blocks={len(self.emis)})")

    # -- line access --------------------------------------------------------
    def line_list(self):
        """Every stored line as (block, wavelength [A])."""
        return [(b, w) for b in sorted(self.emis) for w in self.wl[b]]

    def find_line(self, block, wl):
        """Index of the line nearest wl [A] in a block ('o_3', 'h', ...)."""
        if block not in self.emis:
            raise KeyError(f"no emissivity block '{block}' "
                           f"(available: {sorted(self.emis)})")
        k = int(np.argmin(np.abs(self.wl[block] - wl)))
        if abs(self.wl[block][k] - wl) > 0.01 * wl + 2.0:
            raise ValueError(f"nearest line in '{block}' is "
                             f"{self.wl[block][k]:.1f} A, far from {wl}")
        return k

    def line_luminosity(self, block, wl, photons=False):
        """L_line [erg/s], or the photon rate [photons/s] with photons=True."""
        k = self.find_line(block, wl)
        L = float((self.emis[block][k] * self.vol_cm3).sum())
        if photons:
            L /= HC_ERG_A / self.wl[block][k]
        return L

    # -- projection ---------------------------------------------------------
    def line_map(self, block, wl, axis="z", npix=256, slab=None,
                 unit="flux", photons=False, bounds=None):
        """Projected map of one line.

        block : emissivity block ('h' for the SH95 H I lines, else
                '<el>_<stage>', e.g. 'o_3'); wl : wavelength [A] (nearest
        line is used); axis : projection axis; slab : (lo, hi) cut along
        the line of sight in code units; bounds : (lo, hi) image square in
        code units (default: the box holding every leaf).
        unit : 'flux'      -> surface brightness [erg/s/cm^2]
                              (sums to L_line when multiplied by the
                              pixel area);
               'intensity' -> specific intensity [erg/s/cm^2/sr]
                              (= flux / 4 pi; the emission is isotropic
                              and the nebula is optically thin to it).
        photons : divide by the photon energy hc/lambda of THIS line ->
                  [photons/s/cm^2] or [photons/s/cm^2/sr].
        Returns (image, extent).
        """
        k = self.find_line(block, wl)
        lum = self.emis[block][k] * self.vol_cm3
        img, extent, apix = self._deposit(lum, axis, npix, slab, bounds)
        img = img / apix
        if unit == "intensity":
            img = img / (4.0 * np.pi)
        elif unit != "flux":
            raise ValueError("unit must be 'flux' or 'intensity'")
        if photons:
            img = img / (HC_ERG_A / self.wl[block][k])
        return img, extent

    def field_map(self, field, axis="z", npix=256, weight="EM", slab=None,
                  bounds=None):
        """Line-of-sight weighted-average map of a state field.

        field : 'T_e', 'n_e', 'x_HI', ... (see .fields); weight : 'EM'
        (n_e^2 V), 'ne' (n_e V), 'nH' (n_H V), or 'V'.  Returns
        (image, extent); empty pixels are NaN.
        """
        f = self.fields[field]
        if f.ndim != 1:
            raise ValueError(f"'{field}' is not a scalar field")
        if weight == "EM":
            w = self.fields["n_e"]**2 * self.vol_cm3
        elif weight == "ne":
            w = self.fields["n_e"] * self.vol_cm3
        elif weight == "nH":
            w = self.fields["n_H"] * self.vol_cm3
        elif weight == "V":
            w = self.vol_cm3.copy()
        else:
            raise ValueError("weight must be 'EM', 'ne', 'nH', or 'V'")
        num, extent, _ = self._deposit(f * w, axis, npix, slab, bounds)
        den, _, _ = self._deposit(w, axis, npix, slab, bounds)
        with np.errstate(invalid="ignore", divide="ignore"):
            img = num / den
        img[den <= 0.0] = np.nan
        return img, extent


    # -- ready-made figures (notebook use) -----------------------------------
    def _show(self, img, extent, title, cbar_label, log, ax):
        import matplotlib.pyplot as plt
        show = img
        if log:
            with np.errstate(divide="ignore", invalid="ignore"):
                show = np.log10(np.where(img > 0, img, np.nan))
            cbar_label = r"$\log_{10}$ " + cbar_label
        if ax is None:
            fig, ax = plt.subplots(figsize=(5.4, 4.4))
        else:
            fig = ax.figure
        im = ax.imshow(show.T, origin="lower", extent=extent, cmap="inferno")
        fig.colorbar(im, ax=ax, label=cbar_label)
        ax.set_xlabel("(code units)")
        ax.set_ylabel("(code units)")
        ax.set_title(title)
        return fig, ax

    def plot_line(self, block, wl, axis="z", npix=256, slab=None,
                  unit="flux", photons=False, log=True, ax=None, bounds=None):
        """Line map as a ready-made matplotlib figure; returns (fig, ax).

        Same options as line_map plus log (log10 color scale, default on)
        and ax (draw into an existing Axes, e.g. a subplot grid).
        """
        img, ext = self.line_map(block, wl, axis=axis, npix=npix,
                                 slab=slab, unit=unit, photons=photons,
                                 bounds=bounds)
        k = self.find_line(block, wl)
        title = block.replace("_", " ") + f" {self.wl[block][k]:.0f}" + r" \AA"
        eu = "photons" if photons else "erg"
        if unit == "intensity":
            lbl = r"$I$ [" + eu + r" s$^{-1}$ cm$^{-2}$ sr$^{-1}$]"
        else:
            lbl = r"$S$ [" + eu + r" s$^{-1}$ cm$^{-2}$]"
        return self._show(img, ext, title, lbl, log, ax)

    def plot_field(self, field, axis="z", npix=256, weight="EM",
                   slab=None, log=False, ax=None, bounds=None):
        """Field map as a ready-made matplotlib figure; returns (fig, ax)."""
        img, ext = self.field_map(field, axis=axis, npix=npix,
                                  weight=weight, slab=slab, bounds=bounds)
        lbl = field.replace("_", r"\_")
        title = lbl + f" ({weight}-weighted)"
        return self._show(img, ext, title, lbl, log, ax)

    # -- planar slices (value at a plane, not a projection) -----------------
    def slice_line(self, block, wl, axis="z", coord=0.0, npix=512,
                   bounds=None):
        """True planar slice of one line's leaf emissivity [erg/s/cm^3].

        value = the leaf emissivity of the line nearest ``wl`` [A] in
        ``block`` ('o_3', 'h', ...); returns (img, extent).  The emissivity
        file always carries leaf sizes, so the exact containing-cell slice is
        used.  Cube media only.
        """
        refuse_clump_medium(self, "slice_line")
        k = self.find_line(block, wl)
        value = self.emis[block][k]
        return leaf_slice(self.xyz[0], self.xyz[1], self.xyz[2], self._half,
                          value, axis=axis, coord=coord, bounds=bounds,
                          npix=npix)

    def plot_line_slice(self, block, wl, axis="z", coord=0.0, npix=512,
                        bounds=None, log=True, ax=None, cmap="inferno"):
        """Slice one line's emissivity and draw it; returns (fig, ax)."""
        img, ext = self.slice_line(block, wl, axis=axis, coord=coord,
                                    npix=npix, bounds=bounds)
        k = self.find_line(block, wl)
        title = (block.replace("_", " ") + f" {self.wl[block][k]:.0f}"
                 + r" \AA{} slice " + f"{axis}={coord:g}")
        cbar = r"$\epsilon$ [erg s$^{-1}$ cm$^{-3}$]"
        return plot_slice(img, ext, ax=ax, log=log, cmap=cmap,
                          cbar_label=cbar, title=title, axis=axis)


# ---------------------------------------------------------------------------
# the rates / state file
# ---------------------------------------------------------------------------
class RatesData(_LeafSliceable):
    """Leaf state + rates from '<base>_rates.h5' (or any section file that
    carries LeafXYZ plus scalar leaf fields).

    Inherits the slice / cutout helpers of _LeafSliceable.  ``self.size`` is
    the 'LeafSize' block (cube width or clump diameter) when the file has one, else None --
    in which case the slice falls back to a nearest-leaf lookup.
    """

    # sections that are not scalar leaf fields
    _SKIP = ("LeafXYZ", "LeafSize", "E_bin", "dE_bin")

    def __init__(self, fname):
        sec = read_sections(fname)
        self.fname = fname

        xyz = sec["LeafXYZ"]["data"]
        if xyz.shape[0] != 3:
            xyz = xyz.T
        self.xyz = np.asarray(xyz, dtype=float)      # (3, nleaf), code units
        self.nleaf = self.xyz.shape[1]
        self.dist_cm = float(file_keyword(sec, "DIST_CM", 1.0))
        self.grid_type = grid_type(sec)

        if "LeafSize" in sec and sec["LeafSize"]["data"] is not None:
            self.size = np.asarray(sec["LeafSize"]["data"], float).ravel()
        else:
            self.size = None

        self.fields = {}      # name -> 1D leaf field
        for name, s in sec.items():
            if name in self._SKIP or name.startswith("NNU_"):
                continue
            data = s["data"]
            if data is None:
                continue
            arr = np.asarray(data, float)
            if arr.ndim == 1 and arr.size == self.nleaf:
                self.fields[name] = arr
            # 2D blocks (J_nu, x_<el>_stages) are not scalar fields -> skipped

    def info(self):
        """Print a summary (nice in a notebook)."""
        has = "yes" if self.size is not None else "no"
        print(f"{self.fname}: {self.nleaf} leaves ({self.grid_type}), "
              f"LeafSize present: {has}")
        print("fields:", ", ".join(sorted(self.fields)))

    def __repr__(self):
        return (f"RatesData('{self.fname}', nleaf={self.nleaf}, "
                f"leafsize={self.size is not None}, "
                f"fields={len(self.fields)})")


# ---------------------------------------------------------------------------
# the He I 2^3S metastable diagnostic file
# ---------------------------------------------------------------------------
def _default_atomic_dir():
    """data/atomic relative to this file (tools/python/../../data/atomic)."""
    return os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "..", "data", "atomic")


def read_line10833(atomic_dir=None):
    """Read the LINE10833 fine-structure constants from hei_metastable.txt.

    Returns a (3, 3) array of rows (vacuum wavelength [A], oscillator strength
    f, Einstein A [s^-1]) for the 2^3S -> 2^3P_{0,1,2} components, in file
    order (J' = 0, 1, 2).  ``atomic_dir`` defaults to the in-tree data/atomic.
    """
    if atomic_dir is None:
        atomic_dir = _default_atomic_dir()
    rows = []
    with open(os.path.join(atomic_dir, "hei_metastable.txt")) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln.startswith("#") or not ln:
                continue
            t = ln.split()
            if t[0] == "LINE10833":
                rows.append([float(x) for x in t[1:4]])
    if len(rows) != 3:
        raise ValueError("expected 3 LINE10833 rows in hei_metastable.txt, "
                         f"found {len(rows)}")
    return np.asarray(rows, float)


class HeiMetaData(_LeafProjectable):
    """He I 2^3S metastable diagnostic from '<base>_heimeta' (par%hei_metastable).

    Carries the 2^3S density n_2s3 [cm^-3], the 2^3S photoionization rate Phi_3
    [s^-1] and its heating Gamma_3 [erg s^-1 per atom], the recombination
    coefficient into 2^3S alpha_3 [cm^3 s^-1], n_H, n_e, T_e, and the leaf
    geometry (files written before 2026-09-25 lack alpha_3 and Gamma_3).  Adds a line-of-sight ``column_map``
    (from _LeafProjectable) and a ``tau10833_map`` for the 10833 A line-center
    optical depth, using the fine-structure constants from
    data/atomic/hei_metastable.txt (Stage 2 of md/HEI_10833_PLAN.md).
    """

    def __init__(self, fname, atomic_dir=None):
        sec = read_sections(fname)
        self.fname = fname

        xyz = sec["LeafXYZ"]["data"]
        if xyz.shape[0] != 3:
            xyz = xyz.T
        self.xyz = np.asarray(xyz, dtype=float)      # (3, nleaf), code units
        self.nleaf = self.xyz.shape[1]
        self.size = np.asarray(sec["LeafSize"]["data"], float).ravel()
        self.dist_cm = float(file_keyword(sec, "DIST_CM", 1.0))
        self.grid_type = grid_type(sec)
        self.a31 = float(sec["n_2s3"]["attrs"].get("A31", np.nan))

        self.fields = {}
        for name in ("n_2s3", "Phi_3", "alpha_3", "Gamma_3", "n_H", "n_e",
                     "T_e"):
            if name in sec and sec[name]["data"] is not None:
                self.fields[name] = np.asarray(sec[name]["data"], float).ravel()
        self.vol_cm3 = leaf_volume_cm3(self.size, self.dist_cm, self.grid_type)
        self.lines10833 = read_line10833(atomic_dir)     # (3, 3): lam[A], f, A

    def info(self):
        n3 = self.fields["n_2s3"]
        print(f"{self.fname}: {self.nleaf} leaves ({self.grid_type}), "
              f"max n_2s3 = {n3.max():.3e} cm^-3, "
              f"max Phi_3 = {self.fields['Phi_3'].max():.3e} s^-1")
        print("fields:", ", ".join(sorted(self.fields)))
        print("10833 components (vac A, f, A s^-1):",
              ", ".join("%.3f/%.4f/%.3e" % (r[0], r[1], r[2])
                        for r in self.lines10833))

    def __repr__(self):
        return (f"HeiMetaData('{self.fname}', nleaf={self.nleaf})")

    # -- 10833 line-center opacity ------------------------------------------
    def _component_rows(self, component):
        """Rows of self.lines10833 selected by ``component``:
        'doublet' -> the blended J'=1,2 pair; 'all' -> all three; an int
        0/1/2 -> that single fine-structure component."""
        if component == "doublet":
            return self.lines10833[[1, 2], :]
        if component == "all":
            return self.lines10833
        i = int(component)
        if i not in (0, 1, 2):
            raise ValueError("component must be 'doublet', 'all', or 0/1/2")
        return self.lines10833[[i], :]

    def kappa0_10833(self, v_turb=0.0, component="doublet"):
        """Leaf line-center absorption coefficient [cm^-1] of the 10833 line.

        kappa_0 = sqrt(pi) e^2/(m_e c) sum_i f_i (lambda_i/b) n_3, with the
        Doppler b-parameter b = sqrt(2 k T_e/m_He + v_turb^2).  ``v_turb`` is
        the turbulent velocity [km/s].  For ``component='doublet'`` the two
        blended J'=1,2 components (10833.217, 10833.306 A, 0.089 A apart, far
        inside the thermal Doppler width) are summed at line center; 'all' sums
        all three; an int selects one.  Returns a 1D array over the leaves.
        """
        Te = self.fields["T_e"]
        n3 = self.fields["n_2s3"]
        vt_cms = float(v_turb) * 1.0e5
        b = np.sqrt(2.0 * KB_CGS * Te / M_HE_G + vt_cms**2)   # cm/s
        rows = self._component_rows(component)
        # sum_i f_i lambda_i [cm] over the selected fine-structure components.
        f_lam = np.sum(rows[:, 1] * rows[:, 0] * 1.0e-8)
        return SQRTPI_E2_MEC * f_lam * n3 / b                 # cm^-1

    def tau10833_map(self, v_turb=0.0, component="doublet", axis="z",
                     npix=256, slab=None, warn=True, bounds=None):
        """Line-center optical depth map tau_0 = integral kappa_0 dl of the
        10833 A line.

        Uses the same flux-conserving deposit as ``column_map`` on the leaf
        opacity kappa_0 [cm^-1] (kappa_0 * V summed along the LOS, divided by
        the pixel area = integral kappa_0 dl).  ``component`` = 'doublet'
        (default; the blended J'=1,2 pair), 'all', or 0/1/2; ``v_turb`` [km/s].
        When ``warn`` and any pixel has line-center tau > 1, prints a warning:
        the diagnostic assumes optically thin 10833 (line transfer is out of
        scope; see md/HEI_10833_PLAN.md sec. 5).  Returns (image, extent).
        """
        kappa = self.kappa0_10833(v_turb=v_turb, component=component)
        img, extent, apix = self._deposit(kappa * self.vol_cm3, axis, npix,
                                           slab, bounds)
        tau = img / apix
        if warn and np.nanmax(tau) > 1.0:
            print("warning: line-center tau_10833 > 1 (max = %.2f) in %d "
                  "pixel(s) -- the optically-thin assumption fails there; "
                  "line transfer is out of scope (see HEI_10833_PLAN sec. 5)"
                  % (np.nanmax(tau), int(np.count_nonzero(tau > 1.0))))
        return tau, extent

    # -- ready-made figures --------------------------------------------------
    def plot_column(self, field="n_2s3", axis="z", npix=256, slab=None,
                    log=True, ax=None, cmap="inferno", bounds=None):
        """Column-density map as a matplotlib figure; returns (fig, ax)."""
        img, ext = self.column_map(field, axis=axis, npix=npix, slab=slab,
                                   bounds=bounds)
        lbl = r"$N$(" + field.replace("_", r"\_") + r") [cm$^{-2}$]"
        return plot_slice(img, ext, ax=ax, log=log, cmap=cmap,
                          cbar_label=lbl, title=field.replace("_", r"\_")
                          + " column", axis=axis)

    def plot_tau10833(self, v_turb=0.0, component="doublet", axis="z",
                      npix=256, slab=None, log=True, ax=None, cmap="inferno",
                      bounds=None):
        """10833 optical-depth map as a matplotlib figure; returns (fig, ax)."""
        img, ext = self.tau10833_map(v_turb=v_turb, component=component,
                                     axis=axis, npix=npix, slab=slab,
                                     bounds=bounds)
        return plot_slice(img, ext, ax=ax, log=log, cmap=cmap,
                          cbar_label=r"$\tau_0$(10833)",
                          title=r"He\,\textsc{i} 10833 " + str(component)
                          + r" $\tau_0$", axis=axis)


# ---------------------------------------------------------------------------
# command line: quick-look maps
# ---------------------------------------------------------------------------
def _main():
    import argparse
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ap = argparse.ArgumentParser(
        description="MoCHII quick-look maps (projection) and slices")
    ap.add_argument("infile", help="<base>_emis.h5 or <base>_rates.h5")
    ap.add_argument("--line", nargs=2, metavar=("BLOCK", "WL"),
                    help="projected line map: block ('o_3', 'h', ...) + "
                         "wavelength [A] (emis file)")
    ap.add_argument("--unit", default="flux", choices=["flux", "intensity"],
                    help="line map unit: flux [erg/s/cm^2] or intensity "
                         "[erg/s/cm^2/sr] (default flux)")
    ap.add_argument("--photons", action="store_true",
                    help="photon units instead of erg (divide by hc/lambda)")
    ap.add_argument("--field", help="projected field map: T_e, n_e, x_HI, ...")
    ap.add_argument("--weight", default="EM",
                    help="field-map weight: EM, ne, nH, V (default EM)")
    ap.add_argument("--slice", metavar="FIELD",
                    help="planar slice of a scalar leaf field "
                         "(T_e, n_e, x_HI, ...) at --axis = --coord")
    ap.add_argument("--coord", type=float, default=0.0,
                    help="plane position along --axis [code units] "
                         "(default 0)")
    ap.add_argument("--column", metavar="FIELD",
                    help="line-of-sight column-density map of a leaf field "
                         "(n_2s3, n_e, ...) from a <base>_heimeta file")
    ap.add_argument("--tau10833", action="store_true",
                    help="10833 A line-center optical-depth map "
                         "(<base>_heimeta file)")
    ap.add_argument("--component", default="doublet",
                    help="10833 component: doublet (default), all, 0, 1, 2")
    ap.add_argument("--vturb", type=float, default=0.0,
                    help="turbulent velocity [km/s] for the 10833 b-parameter")
    ap.add_argument("--axis", default="z", choices=["x", "y", "z"])
    ap.add_argument("--npix", type=int, default=256)
    ap.add_argument("--log", action="store_true", help="log10 color scale")
    ap.add_argument("--out", default=None, help="output PNG")
    args = ap.parse_args()

    names = _section_names(args.infile)
    is_emis = any(n.startswith("emis_") for n in names)
    is_heimeta = "n_2s3" in names

    if args.column:
        d = HeiMetaData(args.infile)
        fig, ax = d.plot_column(args.column, axis=args.axis, npix=args.npix,
                                log=args.log)
        base = f"column_{args.column}_{args.axis}"
    elif args.tau10833:
        d = HeiMetaData(args.infile)
        fig, ax = d.plot_tau10833(v_turb=args.vturb, component=args.component,
                                  axis=args.axis, npix=args.npix, log=args.log)
        base = f"tau10833_{args.component}_{args.axis}"
    elif args.slice:
        d = EmisData(args.infile) if is_emis else RatesData(args.infile)
        fig, ax = d.plot_field_slice(args.slice, axis=args.axis,
                                     coord=args.coord, npix=args.npix,
                                     log=args.log)
        base = f"slice_{args.slice}_{args.axis}{args.coord:g}"
    elif args.line:
        d = EmisData(args.infile)
        block, wl = args.line[0], float(args.line[1])
        fig, ax = d.plot_line(block, wl, axis=args.axis, npix=args.npix,
                              unit=args.unit, photons=args.photons,
                              log=args.log)
        k = d.find_line(block, wl)
        base = f"map_{block}_{int(round(d.wl[block][k]))}"
    elif args.field:
        d = EmisData(args.infile)
        fig, ax = d.plot_field(args.field, axis=args.axis, npix=args.npix,
                               weight=args.weight, log=args.log)
        base = f"map_{args.field}_{args.weight}"
    else:
        if is_emis:
            d = EmisData(args.infile)
        elif is_heimeta:
            d = HeiMetaData(args.infile)
        else:
            d = RatesData(args.infile)
        d.info()
        if is_emis:
            print("stored lines:")
            for b, w in d.line_list():
                print(f"  {b:8s} {w:12.2f} A")
        return

    fig.tight_layout()
    out = args.out or base + ".png"
    fig.savefig(out, dpi=200)
    print("written:", out)


if __name__ == "__main__":
    _main()
