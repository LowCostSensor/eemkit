"""Normalisation to Raman units (Lawaetz & Stedmon 2009, Appl. Spectrosc. 63:936-940).

Intensities are divided by the area of the water Raman peak of a pure-water
blank measured in the same session, integrated over emission at a fixed
excitation. Lawaetz & Stedmon used excitation 350 nm and emission 381-426 nm.

The water EEM is normally the blank itself (Milli-Q). When the blank is
another solvent (e.g. methanol or ethanol extracts), a pure-water EEM
measured in the same session goes in the optional ``raman_intensity``
variable (pairing-table column ``eem_raman_file``, or ``raman_scan_file`` for
a single emission scan at the Raman excitation): the blank is then only
subtracted, and the Raman area is taken from the water. A blank whose peak is
not at the Raman shift of water raises a warning. Without any water
measurement (or for front-face data), :func:`skip_raman` records why the
EEMs are left in the instrument's units.
Without instrument spectral correction the result is internally consistent
but not comparable with Raman units from other instruments.
"""

from __future__ import annotations

import warnings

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
from eemkit.errors import CorrectionError, EEMKitWarning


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


#: Raman shift of the O-H stretch of liquid water (cm-1), and how far the peak of a blank
#: may lie from it before eemkit says the blank does not look like water. Methanol
#: (C-H, ~2840 cm-1) and ethanol (~2930 cm-1) lie 470-560 cm-1 away.
WATER_SHIFT_CM1 = 3400.0
WATER_SHIFT_TOLERANCE_CM1 = 250.0
SKIP_STEP = "skip_raman"


def raman_peak_shift(
    spectrum: xr.DataArray, *, ex: float, em_range: tuple[float, float]
) -> xr.DataArray:
    """Raman shift (cm-1) of the highest point of ``spectrum`` (dims ``..., ex, em``)
    at excitation ``ex`` inside ``em_range``, refined by a parabola through the
    three highest grid points. NaN where there is no clear peak inside the
    range (flat or monotonic spectrum, too few points, no data)."""
    exs = spectrum["ex"].values
    row = spectrum.sel(ex=exs[np.isclose(exs, ex)][0])
    em = row["em"].values
    inside = (em >= em_range[0]) & (em <= em_range[1])
    x = em[inside]

    def shift_of(values: np.ndarray) -> float:
        y = values[inside]
        if x.size < 3 or not np.isfinite(y).all():
            return np.nan
        span = y.max() - y.min()
        i = int(np.argmax(y))
        if span <= 0 or i in (0, y.size - 1) or y[i] - max(y[0], y[-1]) < 0.25 * span:
            return np.nan
        y0, y1, y2 = y[i - 1:i + 2]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        peak = x[i] + off * (x[i + 1] - x[i - 1]) / 2
        return float(1e7 / ex - 1e7 / peak)

    axis = row.get_axis_num("em")
    shifts = np.apply_along_axis(shift_of, axis, row.values)
    dims = tuple(d for d in row.dims if d != "em")
    return xr.DataArray(shifts, dims=dims, coords={d: row[d].values for d in dims})


def normalize_raman(
    ds: xr.Dataset,
    *,
    ex: float,
    em_range: tuple[float, float],
    baseline: bool = False,
    missing: str = "error",
) -> xr.Dataset:
    """Divide the EEMs by the Raman area of pure water measured with each sample.

    The area is taken from the sample's water EEM or emission scan
    (``raman_intensity``) when one is paired, otherwise from its blank
    (``blank_intensity``), which is then expected to be water: if the blank's
    peak in ``em_range`` is not at the Raman shift of water (3400 +- 250
    cm-1), an :class:`~eemkit.errors.EEMKitWarning` says so (a methanol or
    ethanol blank would give a wrong unit without any error) and the samples
    are listed in the history (``blank_peak_not_water``).

    ``intensity``, ``blank_intensity`` and ``raman_intensity`` are divided.
    The area (a.u. nm) is stored as the coordinate ``raman_area(sample)`` and
    the intensity units become ``R.U.``; with ``raman_intensity`` present,
    ``raman_reference(sample)`` says where each area comes from (``water
    EEM``, ``water scan``, ``blank`` or empty). ``missing`` controls samples
    with neither.
    """
    step = "normalize_raman"
    require_vars(ds, "intensity", step=step)
    has_water = "raman_intensity" in ds.data_vars
    if not has_water:
        require_vars(ds, "blank_intensity", step=step)
    require_not_done(ds, step)
    require_not_done(ds, SKIP_STEP)
    require_not_after(ds, step, "remove_scatter")
    if has_water:
        water = has_data(ds["raman_intensity"])
        reference = ds["raman_intensity"]
        if "blank_intensity" in ds.data_vars:
            reference = xr.where(water, ds["raman_intensity"], ds["blank_intensity"])
    else:
        water = xr.zeros_like(ds["sample"], dtype=bool)
        reference = ds["blank_intensity"]
    area = raman_area(reference, ex=ex, em_range=em_range, baseline=baseline)
    what = "water EEM or blank for the Raman area" if has_water else "blank for the Raman area"
    ds, ok = resolve_missing(ds, np.isfinite(area), missing, step, what)
    area = area.sel(sample=ds["sample"].values)
    water = water.sel(sample=ds["sample"].values)
    if ((area <= 0) & ok).any():
        bad = list(ds["sample"].values[((area <= 0) & ok).values])
        raise CorrectionError(f"{step}: non-positive Raman area for {bad}")

    extra = {}
    from_blank = (ok & ~water).values
    if from_blank.any():
        shifts = raman_peak_shift(ds["blank_intensity"].isel(sample=from_blank), ex=ex,
                                  em_range=em_range)
        off = np.abs(shifts.values - WATER_SHIFT_CM1) > WATER_SHIFT_TOLERANCE_CM1
        if off.any():
            ids = [str(s) for s in shifts["sample"].values[off]]
            seen = shifts.values[off]
            water_em = 1e7 / (1e7 / ex - WATER_SHIFT_CM1)
            warnings.warn(
                f"{step}: the Raman peak of the blank of {len(ids)} sample(s) (e.g. {ids[0]}) "
                f"is at {np.median(seen):.0f} cm-1, not at water's {WATER_SHIFT_CM1:.0f} cm-1 "
                f"({water_em:.0f} nm at ex {ex:g} nm). If the blank is another solvent "
                "(e.g. methanol ~2840, ethanol ~2930 cm-1), pair a pure-water EEM or scan "
                "(eem_raman_file, raman_scan_file): the Raman units would be wrong",
                EEMKitWarning, stacklevel=2)
            extra["blank_peak_not_water"] = ids

    scale = xr.where(ok, area, 1.0)
    units = "R.U." if bool(ok.all()) else "R.U. (a.u. where raman_normalized is False)"
    out = ds.copy()
    for name in ("intensity", "blank_intensity", "raman_intensity"):
        if name in ds.data_vars:
            out[name] = (ds[name] / scale).assign_attrs(ds[name].attrs, units=units)
    out = out.assign_coords(raman_area=area.where(ok).assign_attrs(units="a.u. nm"),
                            raman_normalized=ok)
    if has_water:
        kind = (ds["raman_kind"].values if "raman_kind" in ds.coords
                else np.full(ds.sizes["sample"], "EEM", dtype=object))
        source = np.where(~ok.values, "",
                          np.where(water.values, np.char.add("water ", kind.astype(str)),
                                   "blank"))
        out = out.assign_coords(raman_reference=("sample", source.astype(object)))
        n_water = {f"n_from_water_{k.lower()}": int((ok.values & water.values
                                                     & (kind == k)).sum())
                   for k in ("EEM", "scan") if (kind == k).any() or k == "EEM"}
        extra = {**n_water, "n_from_blank": int((ok & ~water).sum()), **extra}
    return with_history(out, step, method="Lawaetz & Stedmon (2009)", ex=ex,
                        em_range=list(em_range), baseline=baseline, missing=missing,
                        n_normalized=int(ok.sum()), **extra)


def skip_raman(ds: xr.Dataset, *, reason: str) -> xr.Dataset:
    """Record that the EEMs are not normalised to Raman units, and why.

    For data without a water measurement (e.g. samples in another solvent and
    no water measured in the session) or measured front-face. Nothing is
    computed: the step writes a history entry with ``reason``, sets
    ``raman_normalized`` to False for every sample and prevents a later
    :func:`normalize_raman`. The intensities stay in the instrument's units,
    comparable only between samples measured with the same instrument and
    settings.
    """
    step = SKIP_STEP
    require_vars(ds, "intensity", step=step)
    require_not_done(ds, step)
    require_not_done(ds, "normalize_raman")
    require_not_after(ds, step, "remove_scatter")
    reason = str(reason or "").strip()
    if not reason:
        raise CorrectionError(f"{step}: give the reason why the EEMs are not normalised to "
                              "Raman units (it is written in the processing record)")
    flags = xr.DataArray(np.zeros(ds.sizes["sample"], dtype=bool), dims="sample")
    out = ds.copy()
    units = str(ds["intensity"].attrs.get("units", "a.u."))
    out["intensity"] = ds["intensity"].assign_attrs(
        ds["intensity"].attrs, units=f"{units} (not Raman-normalised)")
    out = out.assign_coords(raman_normalized=flags)
    return with_history(out, step, reason=reason, n_samples=int(ds.sizes["sample"]))
