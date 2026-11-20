"""Reader for the TAMUice2016 ice single-scattering database (Yang et al. 2013; Bi & Yang 2017) `[DECISION D18]`.

Layout (`docs/data_map.md` §2.1): ``<tamuice2016>/<habit>/<RoughNNN>/`` holds ``isca.dat`` (74 844 rows = 396
wavelengths x 189 sizes, size fastest; columns wavelength [um], D_max [um], volume [um^3], projected area
[um^2], Q_ext, single-scattering albedo, asymmetry factor) and ``P11.dat``, ``P12.dat``, ``P22.dat``,
``P33.dat``, ``P43.dat``, ``P44.dat``: one header line of 498 scattering angles [deg], then one row per
``isca.dat`` row. P11 is normalized to 4 pi over the sphere; the other files hold ratios to P11.

Port of `legacy/parse_yang_db.ipynb` with the issues of data_map §2.1 fixed: the wavelength block is
asserted to hold exactly 189 rows and the native wavelength used is reported; only that block is read,
by seeking to its rows (the P-files have fixed-width lines; a byte-level newline index, cached in
``cache_dir``, is the fallback), so a ~600 MB P-file is never parsed whole; no hard-coded paths.

Readers do not interpret (CLAUDE.md rule 4): `read_block` returns the native angle grid [deg], native
sizes, P11 and the stored *ratios* under their file names, with ``P43`` kept as the file names it. The
README calls the fifth element P34 in one sentence and P43 in its file list; the file governs, and a
warning names the conflict (rule 3). Denormalization (`denormalize`) and the mapping P43 -> P34
(`mueller_elements`) are separate, explicit functions.
"""
from __future__ import annotations

import subprocess
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

from ..config import REPO_ROOT, cache_dir, load_paths

HABITS = ("single_column", "plate", "hollow_column", "droxtal", "HBR", "SBR", "8_columns", "5_plates",
          "10_plates")
ROUGHNESS = {"Rough000": 0.0, "Rough003": 0.03, "Rough050": 0.5}
ELEMENT_FILES = ("P11", "P12", "P22", "P33", "P43", "P44")
N_SIZES = 189
N_WAVELENGTHS = 396
N_ANGLES = 498
ISCA_COLUMNS = ("wavelength", "dmax", "volume", "projected_area", "qext", "ssa", "asymmetry")
ISCA_UNITS = ("um", "um", "um3", "um2", "1", "1", "1")
WAVELENGTH_TOL_UM = 0.01          # largest accepted |native - requested| wavelength


def root(path=None):
    return Path(path) if path is not None else load_paths()["tamuice2016"]


def case_dir(habit, roughness, path=None):
    if habit not in HABITS:
        raise ValueError(f"habit must be one of {HABITS}")
    if roughness not in ROUGHNESS:
        raise ValueError(f"roughness must be one of {tuple(ROUGHNESS)}")
    d = root(path) / habit / roughness
    if not d.is_dir():
        raise FileNotFoundError(d)
    return d


def read_isca(habit, roughness, path=None):
    """``isca.dat`` as a Dataset on (wavelength, dmax), native units; asserts 396 x 189 rows."""
    f = case_dir(habit, roughness, path) / "isca.dat"
    a = np.loadtxt(f)
    if a.shape != (N_WAVELENGTHS * N_SIZES, 7):
        raise ValueError(f"{f}: shape {a.shape}, expected ({N_WAVELENGTHS * N_SIZES}, 7)")
    a = a.reshape(N_WAVELENGTHS, N_SIZES, 7)
    wl, dmax = a[:, 0, 0], a[0, :, 1]
    if not (np.all(a[:, :, 0] == wl[:, None]) and np.all(a[:, :, 1] == dmax[None, :])):
        raise ValueError(f"{f}: rows are not wavelength-major with size fastest")
    ds = xr.Dataset({nm: (("wavelength", "dmax"), a[:, :, k], dict(units=u))
                     for k, (nm, u) in enumerate(zip(ISCA_COLUMNS, ISCA_UNITS)) if k >= 2},
                    coords=dict(wavelength=("wavelength", wl, dict(units="um")),
                                dmax=("dmax", dmax, dict(units="um", long_name="maximum dimension"))))
    ds.attrs.update(source=str(f), habit=habit, roughness=roughness, roughness_sigma=ROUGHNESS[roughness])
    return ds


def native_wavelength(isca, wavelength_um):
    """Index and value of the native wavelength nearest to `wavelength_um` (within 0.01 um)."""
    wl = isca["wavelength"].values
    i = int(np.argmin(np.abs(wl - wavelength_um)))
    if abs(wl[i] - wavelength_um) > WAVELENGTH_TOL_UM:
        raise ValueError(f"no native wavelength within {WAVELENGTH_TOL_UM} um of {wavelength_um} um")
    return i, float(wl[i])


def _line_offsets(f, rows):
    """Byte offsets of data rows `rows` (0-based, after the header) of a P-file."""
    size = f.stat().st_size
    with open(f, "rb") as fh:
        width = len(fh.readline())
    n_lines = N_WAVELENGTHS * N_SIZES + 1
    if size == width * n_lines:
        return width * (1 + np.asarray(rows)), width
    idx = cache_dir() / "tamuice2016" / "line_index" / f"{f.parent.parent.name}_{f.parent.name}_{f.stem}.npy"
    if not idx.exists():
        idx.parent.mkdir(parents=True, exist_ok=True)
        starts = [0]
        with open(f, "rb") as fh:
            pos = 0
            while chunk := fh.read(1 << 26):
                nl = np.flatnonzero(np.frombuffer(chunk, np.uint8) == 10)
                starts.extend((pos + nl + 1).tolist())
                pos += len(chunk)
        np.save(idx, np.array(starts[:-1] if starts[-1] >= size else starts, np.int64))
    starts = np.load(idx)
    return starts[1 + np.asarray(rows)], None


def _read_rows(f, i_wl):
    """Angles [deg] and the N_SIZES rows of wavelength index i_wl of P-file f."""
    with open(f, "rb") as fh:
        angles = np.array(fh.readline().split(), float)
    rows = i_wl * N_SIZES + np.arange(N_SIZES)
    off, width = _line_offsets(f, rows)
    out = np.empty((N_SIZES, N_ANGLES))
    with open(f, "rb") as fh:
        if width is not None:
            fh.seek(int(off[0]))
            buf = fh.read(width * N_SIZES)
            lines = buf.split(b"\n")[:N_SIZES]
            for k, ln in enumerate(lines):
                out[k] = np.array(ln.split(), float)
        else:
            for k, o in enumerate(off):
                fh.seek(int(o))
                out[k] = np.array(fh.readline().split(), float)
    if angles.size != N_ANGLES:
        raise ValueError(f"{f}: {angles.size} angles in the header, expected {N_ANGLES}")
    return angles, out


def _code_version():
    try:
        return subprocess.run(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def read_block(habit, roughness, wavelength_um, path=None, use_cache=True):
    """Native single-scattering block at the native wavelength nearest `wavelength_um`.

    Returns a Dataset on (dmax, angle): isca columns (volume, projected_area, qext, ssa, asymmetry) and the
    six stored phase-matrix arrays P11, P12, P22, P33, P43, P44 (all but P11 as ratios to P11, as stored).
    Cached as netCDF in ``<cache_dir>/tamuice2016/`` with the source files, the native wavelength and the code
    version in its attributes.
    """
    d = case_dir(habit, roughness, path)
    isca = read_isca(habit, roughness, path)
    i_wl, wl = native_wavelength(isca, wavelength_um)
    if wl != wavelength_um:
        warnings.warn(f"TAMUice2016 has no {wavelength_um} um; using the native {wl} um (data_map §2.1, [GAP G20])",
                      stacklevel=2)
    warnings.warn("TAMUice2016 README names the fifth element P34 in its text and P43.dat in its file list; the "
                  "file name P43 is kept (CLAUDE.md rule 3)", stacklevel=2)
    cf = cache_dir() / "tamuice2016" / f"{habit}_{roughness}_{wl * 1e3:.0f}nm.nc"
    if use_cache and cf.exists():
        return xr.load_dataset(cf)
    sub = isca.isel(wavelength=i_wl)
    angles, data = None, {}
    for nm in ELEMENT_FILES:
        a, rows = _read_rows(d / f"{nm}.dat", i_wl)
        if angles is not None and not np.array_equal(a, angles):
            raise ValueError(f"{nm}.dat: angle header differs from P11.dat")
        angles = a
        data[nm] = rows
    ds = xr.Dataset({nm: (("dmax",), sub[nm].values, sub[nm].attrs) for nm in ISCA_COLUMNS[2:]},
                    coords=dict(dmax=("dmax", sub["dmax"].values, dict(units="um", long_name="maximum dimension")),
                                angle=("angle", angles, dict(units="degree", long_name="scattering angle"))))
    for nm in ELEMENT_FILES:
        attrs = dict(stored_as="P11, normalized to 4 pi over the sphere") if nm == "P11" else \
            dict(stored_as=f"{nm}/P11 (ratio, as in {nm}.dat)")
        ds[nm] = (("dmax", "angle"), data[nm], attrs)
    ds.attrs.update(habit=habit, roughness=roughness, roughness_sigma=ROUGHNESS[roughness], wavelength_um=wl,
                    wavelength_requested_um=float(wavelength_um), source_dir=str(d),
                    source_files=",".join(["isca.dat"] + [f"{nm}.dat" for nm in ELEMENT_FILES]),
                    code_version=f"nurture_oe.ssp.tamuice2016 @ {_code_version()}",
                    reference="Yang et al. (2013), J. Atmos. Sci. 70, 330-347; Bi & Yang (2017), JQSRT 189, 228-237")
    if use_cache:
        cf.parent.mkdir(parents=True, exist_ok=True)
        ds.to_netcdf(cf)
    return ds


def denormalize(ds):
    """Physical elements: P11 and P_ij = (stored ratio) x P11 for the other five (as the legacy notebook)."""
    out = ds.copy()
    for nm in ELEMENT_FILES[1:]:
        out[nm] = ds[nm] * ds["P11"]
        out[nm].attrs = dict(note=f"{nm} = ({nm}/P11 as stored) x P11")
    return out


def mueller_elements(ds, p34_from_p43=-1.0):
    """The six elements in the order of `lidar_ms` (P11, P12, P22, P33, P34, P44), physical (not ratios).

    P34 = p34_from_p43 x P43. For randomly oriented particles with mirror symmetry P43 = -P34 (van de Hulst
    1957; Mishchenko et al. 2002), hence the default -1; whether the file's "P43" follows that convention is
    checked against Lorenz-Mie for near-spherical particles in `tests/test_tamuice2016.py`.
    """
    phys = denormalize(ds)
    return {"P11": phys["P11"].values, "P12": phys["P12"].values, "P22": phys["P22"].values,
            "P33": phys["P33"].values, "P34": p34_from_p43 * phys["P43"].values, "P44": phys["P44"].values}
