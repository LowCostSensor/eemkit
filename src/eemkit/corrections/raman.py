"""Normalisation to Raman units (Lawaetz & Stedmon 2009, Appl. Spectrosc. 63:936-940).

Intensities are divided by the area of the water Raman peak of a pure-water
blank measured in the same session, integrated over emission at a fixed
excitation. Lawaetz & Stedmon used excitation 350 nm and emission 381-426 nm.

The water EEM is normally the blank itself (Milli-Q). When the blank is
another solvent (e.g. methanol or ethanol extracts), a pure-water EEM
measured in the same session goes in the optional ``raman_intensity``
variable (pairing-table column ``eem_raman_file``): the blank is then only
subtracted, and the Raman area is taken from the water EEM.
Without instrument spectral correction the result is internally consistent
but not comparable with Raman units from other instruments.
"""

from __future__ import annotations

import numpy as np
import xarray as xr

from eemkit.core.history import with_history
from eemkit.corrections._common import (
    has_data,
    require_not_after,
    require_not_done,
    require_vars,
    resolve_missing,
)
from eemkit.errors import CorrectionError


def raman_area(
    blank: xr.DataArray,
    *,
    ex: float,
    em_range: tuple[float, float],
    baseline: bool = False,
) -> xr.DataArray:
    """Integrated water Raman peak of ``blank`` (dims ``..., ex, em``).

    The spectrum at excitation ``ex`` (which must be measured) is treated as
    piecewise linear and integrated exactly from ``em_range[0]`` to
    ``em_range[1]``, so the limits need not be grid points. With
    ``baseline=True`` the straight line joining the spectrum at the two limits
    is subtracted first. Result in intensity units x nm; NaN for an all-NaN
    spectrum (no blank).
    """
    exs = blank["ex"].values
    if not np.any(np.isclose(exs, ex)):
        raise CorrectionError(f"raman_area: excitation {ex} nm is not measured "
                              f"({exs.min()}-{exs.max()} nm)")
    lo, hi = em_range
    em = blank["em"].values
    if not (em.min() <= lo < hi <= em.max()):
        raise CorrectionError(f"raman_area: {lo}-{hi} nm is outside the emission range "
                              f"{em.min()}-{em.max()} nm")
    spec = blank.sel(ex=exs[np.isclose(exs, ex)][0])
    inside = (em > lo) & (em < hi)
    x = np.concatenate([[lo], em[inside], [hi]])
    # grid points that enter the integral, including the neighbours of each limit
    used = slice(np.searchsorted(em, lo, side="right") - 1, np.searchsorted(em, hi) + 1)

    def area_of(row: np.ndarray) -> float:
        if np.isnan(row).all():
            return np.nan
        if np.isnan(row[used]).any():
            raise CorrectionError("raman_area: NaN inside the integration range "
                                  "(was scatter removed before normalising?)")
        y = np.concatenate([[np.interp(lo, em, row)], row[inside], [np.interp(hi, em, row)]])
        if baseline:
            y = y - (y[0] + (y[-1] - y[0]) * (x - x[0]) / (x[-1] - x[0]))
        return float(np.trapezoid(y, x))

    axis = spec.get_axis_num("em")
    area = np.apply_along_axis(area_of, axis, spec.values)
    dims = tuple(d for d in spec.dims if d != "em")
    return xr.DataArray(area, dims=dims, coords={d: spec[d].values for d in dims})


def normalize_raman(
    ds: xr.Dataset,
    *,
    ex: float,
    em_range: tuple[float, float],
    baseline: bool = False,
    missing: str = "error",
) -> xr.Dataset:
    """Divide the EEMs by the Raman area of pure water measured with each sample.

    The area is taken from the sample's water EEM (``raman_intensity``) when
    one is paired, otherwise from its blank (``blank_intensity``), which is
    then expected to be water. ``intensity``, ``blank_intensity`` and
    ``raman_intensity`` are divided. The area (a.u. nm) is stored as the
    coordinate ``raman_area(sample)`` and the intensity units become
    ``R.U.``; with ``raman_intensity`` present, ``raman_reference(sample)``
    says where each area comes from (``water EEM``, ``blank`` or empty).
    ``missing`` controls samples with neither.
    """
    step = "normalize_raman"
    require_vars(ds, "intensity", step=step)
    has_water = "raman_intensity" in ds.data_vars
    if not has_water:
        require_vars(ds, "blank_intensity", step=step)
    require_not_done(ds, step)
    require_not_after(ds, step, "remove_scatter")
    if has_water:
        water = has_data(ds["raman_intensity"])
        reference = ds["raman_intensity"]
        if "blank_intensity" in ds.data_vars:
            reference = xr.where(water, ds["raman_intensity"], ds["blank_intensity"])
    else:
        reference = ds["blank_intensity"]
    area = raman_area(reference, ex=ex, em_range=em_range, baseline=baseline)
    what = "water EEM or blank for the Raman area" if has_water else "blank for the Raman area"
    ds, ok = resolve_missing(ds, np.isfinite(area), missing, step, what)
    area = area.sel(sample=ds["sample"].values)
    if ((area <= 0) & ok).any():
        bad = list(ds["sample"].values[((area <= 0) & ok).values])
        raise CorrectionError(f"{step}: non-positive Raman area for {bad}")

    scale = xr.where(ok, area, 1.0)
    units = "R.U." if bool(ok.all()) else "R.U. (a.u. where raman_normalized is False)"
    out = ds.copy()
    for name in ("intensity", "blank_intensity", "raman_intensity"):
        if name in ds.data_vars:
            out[name] = (ds[name] / scale).assign_attrs(ds[name].attrs, units=units)
    out = out.assign_coords(raman_area=area.where(ok).assign_attrs(units="a.u. nm"),
                            raman_normalized=ok)
    extra = {}
    if has_water:
        water = water.sel(sample=ds["sample"].values)
        source = np.where(~ok.values, "", np.where(water.values, "water EEM", "blank"))
        out = out.assign_coords(raman_reference=("sample", source.astype(object)))
        extra = {"n_from_water_eem": int((ok & water).sum()),
                 "n_from_blank": int((ok & ~water).sum())}
    return with_history(out, step, method="Lawaetz & Stedmon (2009)", ex=ex,
                        em_range=list(em_range), baseline=baseline, missing=missing,
                        n_normalized=int(ok.sum()), **extra)
