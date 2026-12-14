"""The full processing chain, driven by one settings file.

The settings are a nested dictionary, stored as TOML, with the sections
``project``, ``spectral``, ``inner_filter``, ``raman``, ``scatter``, ``crop``,
``indices``, ``absorbance``, ``campaigns``, ``parafac`` (with ``split_half``
and ``final``), ``channels``, ``missing`` and ``display``. The same file drives scripts and
the desktop application, so every analysis can be rerun from the command line.

Steps, in the enforced order of the corrections:

1. :func:`load` - read the samples included in the pairing table;
2. :func:`correct_until_raman` - optional instrument spectral correction,
   absorbance blank, inner filter, EEM blank, Raman units;
   :func:`finish_corrections` - scatter, optional interpolation, crop;
3. :func:`compute_indices` - on the Raman-normalised EEMs, before scatter
   removal; :func:`compute_absorbance` - CDOM metrics;
4. :func:`explore` - PARAFAC for a range of ranks with split-half
   validation; :func:`fit_final` - the chosen rank with tighter convergence;
5. :func:`campaign_analysis` - differences between campaigns, along sites
   and with covariates, on any column of :func:`sample_table`;
6. :func:`export_results` - tables, OpenFluor file, figures, settings and
   processing history; :func:`export_campaigns` for campaign analyses.

Defaults that are scientific choices are listed in :data:`DEFAULTS` with
their source; values that depend on the measurement (cuvette path lengths)
have no default and must be set.
"""

from __future__ import annotations

import copy
import json
import platform
import re
import tomllib
import warnings
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from eemkit import absorbance as A
from eemkit import campaigns as K
from eemkit import corrections as C
from eemkit import indices as I
from eemkit import parafac as P
from eemkit.core.history import get_history, has_step
from eemkit.corrections.dilution import has_dilution_columns
from eemkit.corrections.instrument import check_declared, mark_done
from eemkit.corrections.zap import ZAP_VAR
from eemkit.errors import Cancelled, EEMKitWarning, SettingsError
from eemkit.io.loader import load_dataset
from eemkit.io.pairing import read_pairing

Progress = Callable[[str, int, int], None]

#: Default settings. ``None`` means "no default: must be provided".
DEFAULTS: dict = {
    # instrument: EEM file format (eemkit.io.loader.READERS); absorbance_format: "cary60" or
    # "two_column"; already_done: steps the instrument software did ("blank", "inner_filter",
    # "raman"), declared by you and checked against what the files say.
    "project": {"data_root": "", "pairing": "", "output_dir": "", "instrument": "cary_eclipse",
                "absorbance_format": "cary60", "already_done": []},
    # Shimadzu files do not store the excitation wavelengths: first one and step (nm)
    "shimadzu": {"ex_start": None, "ex_step": None},
    # generic matrix files: "em_rows" (first row = excitation) or "ex_rows"
    "matrix_csv": {"orientation": "em_rows"},
    # Instrument-specific factor files (wavelength, factor); empty = not applied.
    # convention: "multiply" (correction factors) or "divide" (response spectra).
    "spectral": {"ex_factors": "", "em_factors": "", "convention": "multiply"},
    # Kothawala et al. (2013): absorbance-based inner-filter correction. apply = false (no
    # absorbance spectra) needs skip_reason, written in the processing record.
    "inner_filter": {"apply": True, "skip_reason": "",
                     "absorbance_path_length_cm": None, "fluorescence_path_length_cm": None},
    # Lawaetz & Stedmon (2009): Raman area of water (the blank, or a water EEM or scan in the
    # pairing table) at ex 350, em 381-426 nm. apply = false (no water measured, front-face)
    # needs skip_reason, written in the processing record.
    "raman": {"apply": True, "skip_reason": "", "ex": 350.0, "em_range": [381.0, 426.0],
              "baseline": False},
    # Band widths (below, above) in nm. 10 nm is the eemR/staRdom default width;
    # check them against the blanks. Raman shift of the solvent: water ~3400 cm-1 (Lakowicz
    # 2006), methanol ~2840, ethanol ~2930; extra_raman_shifts_cm1 removes further Raman bands
    # with the same widths (e.g. [3300] for ethanol's O-H band, or water's in a mixture).
    "scatter": {"raman_shift_cm1": 3400.0, "extra_raman_shifts_cm1": [],
                "rayleigh1": [10.0, 10.0], "raman1": [10.0, 10.0],
                "rayleigh2": [10.0, 10.0], "raman2": [10.0, 10.0],
                "zero_below_rayleigh": None, "interpolate": False},
    "crop": {"ex_min": None, "ex_max": None, "em_min": None, "em_max": None},
    # Regions removed by hand after Raman units: [{sample, ex = [lo, hi], em = [lo, hi],
    # reason}], empty range = whole range. interpolate: false, or "em" / "ex" / "both"
    # to fill them like the scatter bands (indices never use filled values).
    "zap": {"regions": [], "interpolate": False},
    "indices": {"ex_method": "linear", "bix_em_den": 430.0},
    # CDOM metrics. Baseline: mean absorbance 680-700 nm subtracted (Green & Blough 1994;
    # Helms et al. 2008). min_r2: eemkit quality threshold for the log-linear slope fits,
    # not a literature value. doc_column: sample column with DOC (mg/L), for SUVA254.
    "absorbance": {"baseline": [680.0, 700.0], "min_r2": 0.95, "doc_column": ""},
    # Comparison of campaigns, sites and rivers: names of sample columns, and optional
    # site table (by group and site) and covariate table (by group and time).
    "campaigns": {"group": "", "site": "", "time": "", "position": "", "sites_table": "",
                  "covariates_table": ""},
    # Murphy et al. (2013)
    "parafac": {
        "ranks": [2, 3, 4, 5, 6, 7], "n_init": 10, "normalization": "norm", "tol": 1e-6,
        "max_iter": 5000, "random_state": 0, "exclude": [],
        "split_half": {"n_init": 5, "stratify": [], "random_state": 0, "threshold": 0.95},
        "final": {"rank": None, "tol": 1e-8, "max_iter": 20000, "n_init": 20},
    },
    # Filter-based optical channels to check against the PARAFAC components, one table per
    # channel: [channels.T] ex = LED wavelength (nm), em = [filter low, filter high] (nm).
    # Names: letters, digits, "_" and "-" only. Empty = no channels.
    "channels": {},
    "missing": {"policy": "error"},
    # EEM colour map of the figures: "eclipse" (Cary Eclipse rainbow) or "blues"
    "display": {"eem_colours": "eclipse"},
}


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #

def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in over.items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) \
            else copy.deepcopy(v)
    return out


def default_settings() -> dict:
    """A fresh copy of :data:`DEFAULTS`."""
    return copy.deepcopy(DEFAULTS)


def load_settings(path: str | Path) -> dict:
    """Read a settings TOML; keys it does not set take :data:`DEFAULTS`."""
    return _merge(DEFAULTS, tomllib.loads(Path(path).read_text(encoding="utf-8")))


def _toml_value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int | float | np.integer | np.floating):
        return repr(float(v)) if isinstance(v, float | np.floating) else str(int(v))
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    if isinstance(v, list | tuple):
        return "[" + ", ".join(_toml_value(x) for x in v) + "]"
    if isinstance(v, dict):  # inline table, e.g. one zap region
        return "{" + ", ".join(f"{k} = {_toml_value(x)}" for k, x in v.items()
                               if x is not None) + "}"
    raise TypeError(f"cannot write {type(v).__name__} to TOML")


def dumps_settings(settings: dict) -> str:
    """Settings as TOML text. ``None`` values (unset) are written as comments."""
    lines: list[str] = ["# eemkit settings", ""]

    def table(name: str, d: dict) -> None:
        scalars = {k: v for k, v in d.items() if not isinstance(v, dict)}
        if name:
            lines.append(f"[{name}]")
        for k, v in scalars.items():
            lines.append(f"# {k} = (not set)" if v is None else f"{k} = {_toml_value(v)}")
        if name:
            lines.append("")
        for k, v in d.items():
            if isinstance(v, dict):
                table(f"{name}.{k}" if name else k, v)

    table("", settings)
    return "\n".join(lines).rstrip() + "\n"


def save_settings(settings: dict, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dumps_settings(settings), encoding="utf-8")
    return path


def _required(settings: dict, section: str, key: str) -> float:
    v = settings.get(section, {}).get(key)
    if v in (None, ""):
        raise SettingsError(f"{section}.{key} is not set; it depends on your measurement and "
                            "has no default")
    return float(v)


def _resolve(settings: dict, key: str, base: Path | None, section: str = "project") -> Path:
    v = settings[section].get(key, "")
    if not v:
        raise SettingsError(f"{section}.{key} is not set")
    p = Path(v)
    return p if p.is_absolute() or base is None else base / p


# --------------------------------------------------------------------------- #
# Steps
# --------------------------------------------------------------------------- #

def _check(cancelled: Callable[[], bool] | None) -> None:
    if cancelled is not None and cancelled():
        raise Cancelled("cancelled")


def load(settings: dict, base: str | Path | None = None) -> xr.Dataset:
    """Read the included rows of ``project.pairing`` (paths relative to ``base``)."""
    base = Path(base) if base is not None else None
    root = _resolve(settings, "data_root", base)
    table = read_pairing(_resolve(settings, "pairing", base), data_root=root)
    proj = settings["project"]
    return load_dataset(table, data_root=root, eem_format=proj.get("instrument", "cary_eclipse"),
                        abs_format=proj.get("absorbance_format", "cary60"),
                        reader_options=reader_options(settings),
                        raman_scan_ex=float(settings["raman"]["ex"]))


def reader_options(settings: dict) -> dict:
    """Keyword arguments for the EEM reader of ``project.instrument``."""
    inst = settings["project"].get("instrument", "cary_eclipse")
    if inst == "shimadzu":
        s = settings.get("shimadzu", {})
        if s.get("ex_start") in (None, "") or s.get("ex_step") in (None, ""):
            raise SettingsError("shimadzu.ex_start and shimadzu.ex_step are not set: Shimadzu "
                                "files do not store the excitation wavelengths")
        return {"ex_start": float(s["ex_start"]), "ex_step": float(s["ex_step"])}
    if inst == "matrix_csv":
        return {"orientation": settings.get("matrix_csv", {}).get("orientation", "em_rows")}
    return {}


def inner_filter_skip_reason(settings: dict) -> str | None:
    """``None`` if the inner-filter correction is applied, else the reason it is not.

    Raises :class:`~eemkit.errors.SettingsError` when ``inner_filter.apply`` is
    false without a ``skip_reason``: the correction is never left out silently.
    """
    s = settings.get("inner_filter", {})
    apply = s.get("apply", True)
    if not isinstance(apply, bool):
        raise SettingsError(f"inner_filter.apply must be true or false, got {apply!r}")
    if apply:
        return None
    reason = str(s.get("skip_reason") or "").strip()
    if not reason:
        raise SettingsError("inner_filter.apply is false: say why in inner_filter.skip_reason "
                            "(e.g. 'no absorbance measured; samples diluted to A254 < 0.05'); "
                            "it is written in the processing record")
    return reason


def raman_skip_reason(settings: dict) -> str | None:
    """``None`` if the EEMs are normalised to Raman units, else the reason they are not.

    Raises :class:`~eemkit.errors.SettingsError` when ``raman.apply`` is false
    without a ``skip_reason``: the normalisation is never left out silently.
    """
    s = settings.get("raman", {})
    apply = s.get("apply", True)
    if not isinstance(apply, bool):
        raise SettingsError(f"raman.apply must be true or false, got {apply!r}")
    if apply:
        return None
    reason = str(s.get("skip_reason") or "").strip()
    if not reason:
        raise SettingsError("raman.apply is false: say why in raman.skip_reason (e.g. 'samples "
                            "in methanol, no water measured in the session'); it is written in "
                            "the processing record")
    return reason


def extra_raman_shifts(settings: dict) -> list[float]:
    """``scatter.extra_raman_shifts_cm1`` checked: a list of positive numbers."""
    value = settings.get("scatter", {}).get("extra_raman_shifts_cm1") or []
    if isinstance(value, (int, float)):
        value = [value]
    try:
        shifts = [float(v) for v in value]
    except (TypeError, ValueError):
        raise SettingsError("scatter.extra_raman_shifts_cm1 must be a list of Raman shifts in "
                            f"cm-1, e.g. [3300], got {value!r}") from None
    if any(not 500 <= v <= 4500 for v in shifts):
        raise SettingsError(f"scatter.extra_raman_shifts_cm1: {shifts} outside 500-4500 cm-1")
    return shifts


#: farthest measured excitation (nm) used in place of the default ex 350
RAMAN_EX_REACH_NM = 20.0


def raman_window(settings: dict, ex_measured) -> tuple[float, tuple[float, float]]:
    """Excitation and emission window for the Raman area.

    ``raman.ex`` and ``raman.em_range`` as set. When they are the defaults
    (Lawaetz & Stedmon 2009: ex 350, em 381-426 nm) and ex 350 was not
    measured, the measured excitation closest to it (within
    :data:`RAMAN_EX_REACH_NM`) is used, with the window moved so that it covers
    the same Raman shifts (wavenumbers), and a warning says so; e.g. ex 340 gives
    em 369.2-411.3 nm. Values set by you are never changed.
    """
    r = settings["raman"]
    ex = float(r["ex"])
    em_range = (float(r["em_range"][0]), float(r["em_range"][1]))
    d = DEFAULTS["raman"]
    exs = np.asarray(ex_measured, dtype=float)
    if (exs.size == 0 or np.any(np.isclose(exs, ex))
            or (ex, em_range) != (float(d["ex"]), tuple(float(v) for v in d["em_range"]))):
        return ex, em_range
    near = float(exs[np.argmin(np.abs(exs - ex))])
    if abs(near - ex) > RAMAN_EX_REACH_NM:
        return ex, em_range
    moved = tuple(round(1e7 / (1e7 / near - (1e7 / ex - 1e7 / em)), 1) for em in em_range)
    warnings.warn(f"Raman area at ex {near:g} nm, em {moved[0]:g}-{moved[1]:g} nm: "
                  f"ex {ex:g} nm is not measured, so the {em_range[0]:g}-{em_range[1]:g} nm "
                  f"window was moved to cover the same Raman shifts. Set raman.ex and "
                  f"raman.em_range to choose another window", EEMKitWarning, stacklevel=2)
    return near, moved


def correct_until_raman(ds: xr.Dataset, settings: dict,
                        base: str | Path | None = None) -> xr.Dataset:
    """Spectral correction (if factor files are set), absorbance blank, inner
    filter (or, with ``inner_filter.apply = false``, a history entry with the
    reason it is not applied), EEM blank and Raman units (or, with ``raman.apply = false``,
    a history entry with the reason they are not computed); then dilution (when the pairing table
    has dilution columns) and the regions of ``zap.regions``. Factor files are
    relative to ``base``. Steps listed in ``project.already_done`` were done by
    the instrument software: they are recorded, not repeated, and must agree
    with what the files say (:func:`eemkit.corrections.instrument.check_declared`)."""
    done = list(settings["project"].get("already_done") or [])
    raman_skip = raman_skip_reason(settings)
    if raman_skip is not None and "raman" in done:
        raise SettingsError("raman.apply is false, but project.already_done says the instrument "
                            "software normalised to Raman units: keep only one")
    check_declared(ds, done, raman_skipped=raman_skip is not None)
    has_abs = "absorbance" in ds
    skip_reason = inner_filter_skip_reason(settings)
    correct_ife = "inner_filter" not in done and skip_reason is None
    if skip_reason is not None and "inner_filter" in done:
        raise SettingsError("inner_filter.apply is false, but project.already_done says the "
                            "instrument software corrected the inner filter: keep only one")
    if correct_ife or has_abs:
        l_abs = _required(settings, "inner_filter", "absorbance_path_length_cm")
    if correct_ife:
        l_fl = _required(settings, "inner_filter", "fluorescence_path_length_cm")
    missing = settings["missing"]["policy"]
    sp = settings["spectral"]
    files = [bool(sp.get(k)) for k in ("ex_factors", "em_factors")]
    if any(files):
        if not all(files):
            raise SettingsError("spectral: set both ex_factors and em_factors, or neither")
        base = Path(base) if base is not None else None
        ds = C.apply_spectral_correction(
            ds, ex_factors=_resolve(settings, "ex_factors", base, "spectral"),
            em_factors=_resolve(settings, "em_factors", base, "spectral"),
            convention=sp.get("convention", "multiply"))
    diluted = has_dilution_columns(ds)
    if has_abs:
        ds = C.subtract_absorbance_blank(ds, missing=missing)
        if diluted:
            ds = C.match_absorbance_dilution(ds)
    if "inner_filter" in done:
        ds = mark_done(ds, "inner_filter")
    elif skip_reason is not None:
        ds = C.skip_inner_filter(ds, reason=skip_reason)
    else:
        if "blank" in done:
            warnings.warn("the instrument subtracted the blank before eemkit's inner-filter "
                          "correction; eemkit's own order is the opposite (the water Raman "
                          "signal is attenuated too)", EEMKitWarning, stacklevel=2)
            ds = mark_done(ds, "blank")
        ds = C.correct_inner_filter(ds, absorbance_path_length_cm=l_abs,
                                    fluorescence_path_length_cm=l_fl, missing=missing)
    if "blank" in done:
        if not has_step(ds, "subtract_blank"):
            ds = mark_done(ds, "blank")
    else:
        ds = C.subtract_blank(ds, missing=missing)
    if "raman" in done:
        ds = mark_done(ds, "raman")
    elif raman_skip is not None:
        ds = C.skip_raman(ds, reason=raman_skip)
    else:
        r = settings["raman"]
        ex, em_range = raman_window(settings, ds["ex"].values)
        ds = C.normalize_raman(ds, ex=ex, em_range=em_range,
                               baseline=bool(r["baseline"]), missing=missing)
    if diluted:
        ds = C.correct_dilution(ds)
    regions = settings.get("zap", {}).get("regions") or []
    if regions:
        ds = C.zap(ds, regions)
    return ds


def finish_corrections(ds: xr.Dataset, settings: dict) -> xr.Dataset:
    """Scatter removal, optional interpolation of the gaps, crop."""
    s = settings["scatter"]
    widths = {b: tuple(s[b]) for b in C.scatter.BANDS if s.get(b)}
    ds = C.remove_scatter(ds, widths=widths, raman_shift_cm1=float(s["raman_shift_cm1"]),
                          zero_below_rayleigh=s.get("zero_below_rayleigh"),
                          extra_raman_shifts_cm1=extra_raman_shifts(settings))
    zapped = ds[ZAP_VAR] if ZAP_VAR in ds else None
    zap_fill = settings.get("zap", {}).get("interpolate") or False
    if zap_fill and zap_fill not in C.scatter.INTERP_METHODS:
        raise SettingsError(f"zap.interpolate must be false or one of "
                            f"{C.scatter.INTERP_METHODS}, got {zap_fill!r}")
    if s.get("interpolate"):  # the scatter bands; zapped cells only if zap.interpolate
        ds = C.interpolate_missing(
            ds, method=s["interpolate"],
            only=~zapped if zapped is not None else None,
            what="scatter (not the zapped regions)" if zapped is not None else "all")
    if zapped is not None and zap_fill:
        ds = C.interpolate_missing(ds, method=zap_fill, only=zapped, what="zapped regions")
    c = settings["crop"]
    ex = (c.get("ex_min"), c.get("ex_max"))
    em = (c.get("em_min"), c.get("em_max"))
    if any(v is not None for v in ex + em):
        ds = C.crop(ds, ex=ex if any(v is not None for v in ex) else None,
                    em=em if any(v is not None for v in em) else None)
    return ds


def compute_indices(after_raman: xr.Dataset, settings: dict) -> pd.DataFrame:
    """FI, HIX, BIX and Coble peaks, with the sample metadata in front."""
    s = settings["indices"]
    df = I.compute_indices(after_raman, ex_method=s["ex_method"],
                           bix={"em_den": float(s["bix_em_den"])})
    meta = [c for c in after_raman.coords
            if after_raman[c].dims == ("sample",) and c != "sample"
            and after_raman[c].dtype == object and not c.startswith(("eem_", "abs_"))
            and not c.endswith("_file")]
    for c in reversed(meta):
        df.insert(0, c, after_raman[c].to_series().reindex(df.index).values)
    return df


def compute_absorbance(after_raman: xr.Dataset, settings: dict) -> pd.DataFrame:
    """CDOM metrics (a254, a350, spectral slopes, SR, E2:E3, SUVA254 with DOC)."""
    s = settings["absorbance"]
    baseline = tuple(float(v) for v in s["baseline"]) if s.get("baseline") else None
    default = tuple(float(v) for v in DEFAULTS["absorbance"]["baseline"])
    if baseline == default and "absorbance" in after_raman:
        wl = after_raman["absorbance"]["wavelength"].values
        if not ((wl >= baseline[0]) & (wl <= baseline[1])).any():
            # spectra that stop before 680 nm: subtracting the mean over a range where the
            # sample still absorbs would bias every metric, so none is subtracted
            warnings.warn(f"CDOM metrics without baseline correction: the spectra end at "
                          f"{wl.max():.0f} nm, before the {baseline[0]:g}-{baseline[1]:g} nm "
                          f"baseline; set absorbance.baseline to use another range",
                          EEMKitWarning, stacklevel=2)
            baseline = None
    return A.compute_absorbance_metrics(
        after_raman,
        absorbance_path_length_cm=_required(settings, "inner_filter",
                                            "absorbance_path_length_cm"),
        baseline=baseline, min_r2=float(s["min_r2"]), doc=s.get("doc_column") or None)


def parafac_input(corrected: xr.Dataset, settings: dict) -> xr.Dataset:
    """Drop excluded samples; add the split-half stratum coordinate."""
    p = settings["parafac"]
    unknown = sorted(set(p["exclude"]) - set(corrected["sample"].values))
    if unknown:
        raise SettingsError(f"parafac.exclude lists unknown samples: {unknown}")
    ds = corrected.drop_sel(sample=p["exclude"]) if p["exclude"] else corrected
    strat = p["split_half"]["stratify"]
    if strat:
        bad = [c for c in strat if c not in ds.coords]
        if bad:
            raise SettingsError(f"parafac.split_half.stratify: no sample column {bad}")
        ds = ds.assign_coords(stratum=("sample", ["|".join(str(ds[c].values[i]) for c in strat)
                                                  for i in range(ds.sizes["sample"])]))
    return ds


def _fit_kwargs(p: dict, final: dict | None = None, n_jobs: int | None = None) -> dict:
    f = final or {}
    return dict(normalization=p["normalization"] or None, tol=float(f.get("tol", p["tol"])),
                max_iter=int(f.get("max_iter", p["max_iter"])),
                random_state=int(p["random_state"]), n_jobs=n_jobs)


def _split(ds: xr.Dataset, rank: int, p: dict, kw: dict) -> xr.Dataset:
    sh = p["split_half"]
    return P.split_half(ds, rank, stratify="stratum" if "stratum" in ds.coords else None,
                        split_random_state=int(sh["random_state"]),
                        threshold=float(sh["threshold"]), n_init=int(sh["n_init"]), **kw)


@dataclass
class Exploration:
    models: dict[int, xr.Dataset]
    splits: dict[int, xr.Dataset]
    table: pd.DataFrame


def explore(ds: xr.Dataset, settings: dict, *, progress: Progress | None = None,
            cancelled: Callable[[], bool] | None = None,
            n_jobs: int | None = None) -> Exploration:
    """PARAFAC and split-half validation for every rank in ``parafac.ranks``.

    ``cancelled`` is polled between fits; when it returns True,
    :class:`~eemkit.errors.Cancelled` is raised. ``n_jobs``: random starts
    run at the same time (see :func:`eemkit.parafac.fit_parafac`); it does
    not change the result.
    """
    p = settings["parafac"]
    kw = _fit_kwargs(p, n_jobs=n_jobs)
    ranks = [int(r) for r in p["ranks"]]
    models, splits = {}, {}
    for i, r in enumerate(ranks):
        _check(cancelled)
        if progress:
            progress(f"{r} components: fitting", 2 * i, 2 * len(ranks))
        models[r] = P.fit_parafac(ds, r, n_init=int(p["n_init"]), **kw)
        _check(cancelled)
        if progress:
            progress(f"{r} components: split-half", 2 * i + 1, 2 * len(ranks))
        splits[r] = _split(ds, r, p, kw)
    if progress:
        progress("done", 2 * len(ranks), 2 * len(ranks))
    table = P.summary_table(models)
    table["split_half_min_tcc"] = [splits[r].attrs["min_tcc"] for r in table.index]
    table["split_half_validated"] = [bool(splits[r].attrs["validated"]) for r in table.index]
    table["eemqual"] = [P.eemqual(models[r], splits[r])["eemqual"] for r in table.index]
    return Exploration(models, splits, table)


def fit_final(ds: xr.Dataset, settings: dict, *, progress: Progress | None = None,
              cancelled: Callable[[], bool] | None = None,
              n_jobs: int | None = None) -> tuple[xr.Dataset, xr.Dataset]:
    """The rank in ``parafac.final.rank`` with its own convergence settings."""
    p = settings["parafac"]
    final = p["final"]
    if not final.get("rank"):
        raise SettingsError("parafac.final.rank is not set: choose the number of components "
                            "after the exploratory models")
    r = int(final["rank"])
    kw = _fit_kwargs(p, final, n_jobs=n_jobs)
    if progress:
        progress(f"final {r}-component model", 0, 2)
    model = P.fit_parafac(ds, r, n_init=int(final["n_init"]), **kw)
    _check(cancelled)
    if progress:
        progress("split-half validation", 1, 2)
    split = _split(ds, r, p, kw)
    if progress:
        progress("done", 2, 2)
    return model, split


# --------------------------------------------------------------------------- #
# Campaigns, sites and rivers
# --------------------------------------------------------------------------- #

_CHANNEL_NAME = re.compile(r"^[A-Za-z0-9_-]+$")


def channel_specs(settings: dict) -> dict:
    """The ``channels`` section as the argument of :func:`eemkit.parafac.component_signals`.

    Each channel is ``{"ex": LED wavelength, "em": [filter low, filter high]}`` (nm);
    names may hold letters, digits, ``_`` and ``-`` only (they are TOML keys and
    column labels). Raises :class:`SettingsError` for anything else.
    """
    out = {}
    for name, c in (settings.get("channels") or {}).items():
        if not _CHANNEL_NAME.match(str(name)):
            raise SettingsError(f"channels.{name}: use letters, digits, '_' or '-' in the name")
        try:
            ex = float(c["ex"])
            lo, hi = (float(v) for v in c["em"])
        except (KeyError, TypeError, ValueError) as exc:
            raise SettingsError(f"channels.{name} needs ex = LED wavelength (nm) and "
                                "em = [filter low, filter high] (nm)") from exc
        if not lo < hi:
            raise SettingsError(f"channels.{name}: the filter band {lo:g}-{hi:g} nm is empty")
        out[str(name)] = {"ex": ex, "em": (lo, hi)}
    return out


def channel_signals(model: xr.Dataset, settings: dict, reduce: str = "integral"
                    ) -> xr.Dataset | None:
    """Signal of each component in each channel of ``settings['channels']`` (None if none).

    See :func:`eemkit.parafac.component_signals`.
    """
    specs = channel_specs(settings)
    return P.component_signals(model, specs, reduce=reduce) if specs else None


def channel_tables(signals: xr.Dataset) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``signals`` as two tables: per sample, channel and component (signal, share),
    and the sensitivity of each channel to each component (rows = channels)."""
    long = signals[["signal", "share"]].to_dataframe().reset_index()
    long["component"] = "C" + long["component"].astype(str)
    sens = signals["sensitivity"].to_pandas()
    sens.columns = [f"C{c}" for c in sens.columns]
    return long[["sample", "channel", "component", "signal", "share"]], sens


def sample_table(indices: pd.DataFrame | None, model: xr.Dataset | None = None) -> pd.DataFrame:
    """Indices and CDOM metrics, plus Fmax and the share of each component if a model is given.

    Samples left out of the model have no Fmax (empty cells).
    """
    if indices is None and model is None:
        raise SettingsError("compute the indices or fit a PARAFAC model first")
    df = indices.copy() if indices is not None else pd.DataFrame(index=pd.Index(
        model["sample"].values, name="sample"))
    if model is not None:
        fmax = model["fmax"].to_pandas()
        fmax.columns = [f"C{c}_Fmax" for c in fmax.columns]
        df = df.drop(columns=[c for c in fmax.columns if c in df]).join(fmax, how="left")
        if indices is None:
            for c in reversed([c for c in model.coords if model[c].dims == ("sample",)
                               and c != "sample" and model[c].dtype == object]):
                df.insert(0, c, model[c].to_series().reindex(df.index).values)
    fmax_cols = [c for c in df.columns if re.fullmatch(r"C\d+_Fmax", str(c))]
    if fmax_cols:
        comp = K.composition(df, fmax_cols)
        df = df.drop(columns=[c for c in comp.columns if c in df]).join(comp)
    return df


@dataclass
class CampaignAnalysis:
    value: str
    units: pd.DataFrame
    design: pd.DataFrame
    warnings: list[str]
    kruskal: pd.DataFrame
    pairwise: pd.DataFrame
    spatial: pd.DataFrame | None
    covariates: pd.DataFrame | None


def read_table(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, sep=None, engine="python", encoding="utf-8-sig")


def campaign_analysis(table: pd.DataFrame, value: str, settings: dict,
                      base: str | Path | None = None) -> CampaignAnalysis:
    """Differences of ``value`` between times, along sites and with covariates.

    Uses ``settings["campaigns"]``: ``group``, ``time`` and optionally
    ``site``, ``position`` (a column of the site table or of ``table``) and
    the two optional tables (paths relative to ``base``).
    """
    c = settings["campaigns"]
    group, time, site = c.get("group"), c.get("time"), c.get("site") or None
    if not group or not time:
        raise SettingsError("campaigns: choose the group column (e.g. river) and the time "
                            "column (e.g. campaign)")
    base = Path(base) if base is not None else None
    keys = {group, time} | ({site} if site else set())
    numeric = [k for k in table.columns if k not in keys
               and pd.api.types.is_numeric_dtype(table[k])]
    if value not in numeric:
        raise SettingsError(f"campaigns: {value!r} is not a numeric column of the table")
    units = K.site_means(table.reset_index(), numeric, group=group, time=time, site=site)
    notes: list[str] = []
    if c.get("sites_table"):
        if not site:
            raise SettingsError("campaigns: a site table needs the site column")
        units, n = K.join_sites(units, read_table(_resolve(settings, "sites_table", base,
                                                            "campaigns")), group=group, site=site)
        notes += n
    cov_cols: list[str] = []
    if c.get("covariates_table"):
        cov = read_table(_resolve(settings, "covariates_table", base, "campaigns"))
        cov_cols = [k for k in cov.columns if k not in (group, time)
                    and pd.api.types.is_numeric_dtype(cov[k])]
        units, n = K.join_covariates(units, cov, group=group, time=time)
        notes += n
    kw, pairs = K.compare_times(units, value, group=group, time=time)
    position = c.get("position")
    spatial = (K.spatial_trend(units, value, position, group=group, time=time)
               if position and position in units.columns else None)
    if position and position not in units.columns:
        notes.append(f"position column {position!r} not found; no spatial trend")
    covs = K.covariate_correlations(units, value, cov_cols, group=group) if cov_cols else None
    return CampaignAnalysis(value, units, K.design_table(units, group=group, time=time),
                            K.confounding(units, group=group, time=time) + notes, kw, pairs,
                            spatial, covs)


def export_campaigns(out_dir: str | Path, analysis: CampaignAnalysis, settings: dict,
                     figures: bool = True) -> list[Path]:
    """Tables (and figures) of one campaign analysis in ``out_dir``."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    v = analysis.value
    written = []
    for name, df in (("site_means", analysis.units), ("design", analysis.design),
                     (f"{v}_kruskal", analysis.kruskal), (f"{v}_dunn", analysis.pairwise),
                     (f"{v}_spatial", analysis.spatial), (f"{v}_covariates", analysis.covariates)):
        if df is not None and not df.empty:
            written.append(out / f"{name}.csv")
            df.to_csv(written[-1], index=name == "design", float_format="%.6g")
    written.append(out / f"{v}_notes.txt")
    written[-1].write_text("\n".join([analysis.kruskal.attrs.get("method", "")]
                                     + analysis.warnings) + "\n", encoding="utf-8")
    if figures:
        import matplotlib.pyplot as plt

        from eemkit import plot
        c = settings["campaigns"]
        fig = plot.campaign_series(analysis.units, v, group=c["group"], time=c["time"])
        written += plot.save(fig, out / f"{v}_by_{c['time']}")
        plt.close(fig)
        if analysis.spatial is not None:
            fig = plot.along_sites(analysis.units, v, c["position"], group=c["group"])
            written += plot.save(fig, out / f"{v}_along_sites")
            plt.close(fig)
    return written


# --------------------------------------------------------------------------- #
# Export
# --------------------------------------------------------------------------- #

def versions() -> dict[str, str]:
    import scipy

    from eemkit import __version__
    return {"eemkit": __version__, "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__,
            "xarray": xr.__version__}


def export_results(
    out_dir: str | Path,
    settings: dict,
    *,
    corrected: xr.Dataset | None = None,
    indices: pd.DataFrame | None = None,
    exploration: Exploration | None = None,
    model: xr.Dataset | None = None,
    split: xr.Dataset | None = None,
    openfluor: dict | None = None,
    figures: bool = True,
    report: bool = False,
) -> list[Path]:
    """Write whatever results are given; returns the paths written.

    Always writes ``settings.toml`` and ``processing_record.json`` (versions,
    processing history, sample list) so the run can be repeated. With
    ``report=True`` also ``report.html`` (:func:`eemkit.report.write_report`);
    figures and report need matplotlib.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = [save_settings(settings, out / "settings.toml")]
    record: dict = {"versions": versions()}

    if corrected is not None:
        written.append(out / "corrected_eems.nc")
        corrected.to_netcdf(written[-1], engine="scipy")
        record["processing_history"] = get_history(corrected)
        record["samples"] = [str(s) for s in corrected["sample"].values]
        record["spectral_correction"] = C.spectral_correction_status(corrected)
    if indices is not None:
        written.append(out / "indices.csv")
        indices.to_csv(written[-1], float_format="%.6g")
    if exploration is not None:
        written.append(out / "parafac_exploration.csv")
        exploration.table.to_csv(written[-1])
    if model is not None:
        r = model.sizes["component"]
        fmax = model["fmax"].to_pandas()
        fmax.columns = [f"C{c}_Fmax" for c in fmax.columns]
        written.append(out / f"parafac_{r}comp_fmax.csv")
        fmax.to_csv(written[-1], float_format="%.6g")
        for mode in ("ex", "em"):
            written.append(out / f"parafac_{r}comp_{mode}_loadings.csv")
            pd.DataFrame(model[f"{mode}_loadings"].values, index=model[mode].values,
                         columns=[f"C{c}" for c in model["component"].values]
                         ).rename_axis(mode).to_csv(written[-1])
        written.append(P.to_openfluor(model, out / f"parafac_{r}comp_openfluor.txt",
                                      **(openfluor or {})))
        written.append(out / f"parafac_{r}comp_model.nc")
        model.to_netcdf(written[-1], engine="scipy")
        record["parafac"] = {k: model.attrs[k] for k in (
            "explained_variance_pct", "core_consistency_pct", "n_init_at_best_minimum")}
        if split is not None:
            record["parafac"]["split_half_min_tcc"] = split.attrs["min_tcc"]
            record["parafac"]["split_half_validated"] = bool(split.attrs["validated"])
        sig = channel_signals(model, settings)
        if sig is not None:
            long, sens = channel_tables(sig)
            written.append(out / f"parafac_{r}comp_channels.csv")
            long.to_csv(written[-1], index=False, float_format="%.6g")
            written.append(out / f"parafac_{r}comp_channel_sensitivity.csv")
            sens.rename_axis("channel").to_csv(written[-1], float_format="%.6g")
            record["channels"] = channel_specs(settings)
    if figures:
        written += export_figures(out / "figures", settings, exploration, model, split)
    if report:
        from eemkit.report import write_report

        written.append(write_report(out / "report.html", settings, corrected=corrected,
                                    indices=indices, exploration=exploration, model=model,
                                    split=split))

    written.append(out / "processing_record.json")
    written[-1].write_text(json.dumps(record, indent=2, default=str), encoding="utf-8")
    return written


def export_figures(out: Path, settings: dict, exploration: Exploration | None,
                   model: xr.Dataset | None, split: xr.Dataset | None) -> list[Path]:
    """Rank diagnostics, components and leverage figures (needs matplotlib)."""
    import matplotlib.pyplot as plt

    from eemkit import plot

    written: list[Path] = []
    if exploration is not None:
        fig = plot.rank_diagnostics(exploration.table,
                                    threshold=settings["parafac"]["split_half"]["threshold"],
                                    chosen=settings["parafac"]["final"].get("rank"))
        written += plot.save(fig, out / "rank_diagnostics")
        plt.close(fig)
    if model is not None:
        cmap = settings.get("display", {}).get("eem_colours", "blues")
        for name, fig in (("components", plot.components(model, split, cmap=cmap)),
                          ("leverage", plot.leverage(model))):
            written += plot.save(fig, out / name)
            plt.close(fig)
        sig = channel_signals(model, settings)
        if sig is not None:
            fig = plot.channel_signals(sig, model, cmap=cmap)
            written += plot.save(fig, out / "channel_signals")
            plt.close(fig)
    return written
