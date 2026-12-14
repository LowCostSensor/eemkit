"""Discovery of files, the pairing draft and the full pipeline on a synthetic project."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from conftest import cary60_text, eclipse_text

from eemkit import corrections as C
from eemkit import get_history, load_dataset, pipeline, read_pairing
from eemkit.errors import Cancelled, EEMKitWarning, PairingError, SettingsError
from eemkit.io.discover import classify, scan_folder, suggest_pairing

EX = np.arange(240.0, 451.0, 10.0)
EM = np.arange(250.0, 601.0, 2.0)
# (ex centre, ex width, em centre, em width): humic-like, protein-like
COMPONENTS = [(250, 40, 450, 50), (275, 15, 340, 25)]


def _gauss(x, c, w):
    return np.exp(-0.5 * ((x - c) / w) ** 2)


def _eem(scores) -> np.ndarray:
    out = np.zeros((EX.size, EM.size))
    for s, (ce, we, cm, wm) in zip(scores, COMPONENTS, strict=True):
        out += s * np.outer(_gauss(EX, ce, we), _gauss(EM, cm, wm))
    return out


def _blank() -> np.ndarray:
    raman = 1e7 / (1e7 / EX - 3400)
    return 2.0 * _gauss(EM[None, :], raman[:, None], 6.0) + 0.01


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))  # keep the instrument's CRLF line ends as they are


def make_project(root: Path, n: int = 8, seed: int = 0) -> Path:
    """Data folder: n samples (EEM + absorbance), one blank of each kind, two stray files."""
    rng = np.random.default_rng(seed)
    data = root / "data"
    for i in range(n):
        name = f"S{i + 1}"
        scores = rng.lognormal(0, 0.4, len(COMPONENTS)) * 50
        noise = 0.002 * rng.standard_normal((EX.size, EM.size))
        _write(data / "fluo" / f"{name}.csv",
               eclipse_text(name, EX, EM, _eem(scores) + _blank() + noise))
        _write(data / "abs" / f"{name}.csv", cary60_text(name))
    _write(data / "fluo" / "MilliQ.csv", eclipse_text("MilliQ", EX, EM, _blank()))
    wl = np.arange(900, 199, -1) + 0.0
    _write(data / "abs" / "Bianco.csv",
           cary60_text("Bianco", absorbance=np.full((3, wl.size), 0.001), wl=wl))
    _write(data / "fluo" / "notes.csv", "a,b\r\n1,2\r\n")
    (data / "fluo" / "S1.FDSW").write_bytes(b"\x00binary")
    return data


@pytest.fixture
def data_root(tmp_path) -> Path:
    return make_project(tmp_path)


# --------------------------------------------------------------------------- #
# Discovery
# --------------------------------------------------------------------------- #

def test_scan_classifies_files_without_touching_them(data_root):
    before = {p: p.stat().st_mtime_ns for p in data_root.rglob("*")}
    inv = scan_folder(data_root)
    assert {p: p.stat().st_mtime_ns for p in data_root.rglob("*")} == before
    kinds = inv.set_index("file")["kind"]
    assert kinds["fluo/S1.csv"] == "eem" and kinds["abs/S1.csv"] == "absorbance"
    assert kinds["fluo/notes.csv"] == "unknown"
    assert "fluo/S1.FDSW" not in kinds.index  # only CSV files are considered
    blanks = set(inv.loc[inv["is_blank"], "file"])
    assert blanks == {"fluo/MilliQ.csv", "abs/Bianco.csv"}
    row = inv.set_index("file").loc["fluo/S1.csv"]
    assert (row["first_x"], row["last_x"], row["n_scans"]) == (240.0, 450.0, EX.size)


def test_classify_reports_why_a_file_is_not_used(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text("only one line", encoding="utf-8")
    assert classify(p)["problem"] == "fewer than two lines"


def test_draft_pairing_is_excluded_and_explained(data_root):
    draft = suggest_pairing(scan_folder(data_root))
    assert len(draft) == 8
    assert (draft["include"] == "no").all() and (draft["pairing_status"] == "suggested").all()
    s1 = draft.set_index("sample_id").loc["S1"]
    assert s1["abs_file"] == "abs/S1.csv"
    assert s1["eem_blank_file"] == "fluo/MilliQ.csv"
    assert s1["abs_blank_file"] == "abs/Bianco.csv"
    assert "matched by sample name" in s1["pairing_notes"]


def test_draft_leaves_ambiguous_choices_empty(data_root):
    _write(data_root / "fluo" / "blank2.csv", eclipse_text("blank2", EX, EM, _blank()))
    draft = suggest_pairing(scan_folder(data_root))
    row = draft.set_index("sample_id").loc["S1"]
    assert row["eem_blank_file"] == ""
    assert "2 candidates" in row["pairing_notes"]


def test_draft_pairs_blanks_of_one_series_by_name(tmp_path):
    data = tmp_path / "data"
    for name in ("10ppm", "10ppm_u2", "blank", "blank_u2"):
        blank = name.startswith("blank")
        _write(data / "Eclipse" / f"{name}.csv",
               eclipse_text(name, EX, EM, _blank() if blank else _eem([50, 0]) + _blank()))
        _write(data / "Cary 60" / f"{name}.csv",
               cary60_text(labels=[name], params={"Cycle Mode": "Off", "Cycle Count": "1"}))
    inv = scan_folder(data)
    assert (inv["kind"] != "unknown").all()
    assert inv.set_index("file").loc["Cary 60/10ppm_u2.csv", "sample_name"] == "10ppm_u2"
    draft = suggest_pairing(inv).set_index("sample_id")
    assert draft.loc["10ppm", "eem_blank_file"] == "Eclipse/blank.csv"
    assert draft.loc["10ppm_u2", "eem_blank_file"] == "Eclipse/blank_u2.csv"
    assert draft.loc["10ppm", "abs_file"] == "Cary 60/10ppm.csv"
    assert draft.loc["10ppm_u2", "abs_blank_file"] == "Cary 60/blank_u2.csv"
    assert "chosen by name (ending '_u2')" in draft.loc["10ppm_u2", "pairing_notes"]


def test_unchecked_draft_cannot_be_loaded(data_root, tmp_path):
    path = tmp_path / "pairing.csv"
    suggest_pairing(scan_folder(data_root)).to_csv(path, index=False)
    with pytest.raises(ValueError, match="no included rows"):
        load_dataset(read_pairing(path, data_root=data_root), data_root=data_root)


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #

def test_settings_round_trip_keeps_unset_values(tmp_path):
    s = pipeline.default_settings()
    s["parafac"]["final"]["openfluor"] = {"creator": "Ana Lópeé", "doi": ""}
    p = pipeline.save_settings(s, tmp_path / "s.toml")
    text = p.read_text(encoding="utf-8")
    assert "# absorbance_path_length_cm = (not set)" in text
    back = pipeline.load_settings(p)
    assert back == s


def test_path_length_has_no_default(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    s["inner_filter"]["absorbance_path_length_cm"] = None
    with pytest.raises(SettingsError, match="absorbance_path_length_cm"):
        pipeline.correct_until_raman(pipeline.load(s), s)


# --------------------------------------------------------------------------- #
# Full chain
# --------------------------------------------------------------------------- #

def _settings(data_root: Path, tmp_path: Path) -> dict:
    draft = suggest_pairing(scan_folder(data_root))
    draft["include"] = "yes"
    draft.to_csv(tmp_path / "pairing.csv", index=False)
    s = pipeline.default_settings()
    s["project"].update(data_root=str(data_root), pairing=str(tmp_path / "pairing.csv"),
                        output_dir=str(tmp_path / "out"))
    s["inner_filter"].update(absorbance_path_length_cm=1.0, fluorescence_path_length_cm=1.0)
    s["parafac"].update(ranks=[1, 2, 3], n_init=2, max_iter=500)
    s["parafac"]["split_half"].update(n_init=1)
    s["parafac"]["final"].update(rank=2, n_init=2, max_iter=1000)
    return s


def test_full_chain_recovers_components_and_exports(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        raw = pipeline.load(s)
        after = pipeline.correct_until_raman(raw, s)
        cor = pipeline.finish_corrections(after, s)
        idx = pipeline.compute_indices(after, s)
        ds = pipeline.parafac_input(cor, s)
        seen = []
        ex = pipeline.explore(ds, s, progress=lambda m, i, n: seen.append((i, n)))
        model, split = pipeline.fit_final(ds, s)
    assert raw.sizes["sample"] == 8 and np.isnan(cor["intensity"]).any()
    assert list(idx.columns[:2]) == ["pairing_status", "pairing_notes"]
    assert set(idx.columns) >= {"FI", "HIX", "BIX"}
    assert seen[-1] == (6, 6) and list(ex.table.index) == [1, 2, 3]
    assert model.attrs["explained_variance_pct"] > 99

    paths = pipeline.export_results(s["project"]["output_dir"], s, corrected=cor, indices=idx,
                                    exploration=ex, model=model, split=split,
                                    openfluor={"creator": "Test"})
    names = {p.name for p in paths}
    assert {"settings.toml", "processing_record.json", "indices.csv",
            "parafac_2comp_openfluor.txt", "components.pdf"} <= names
    record = Path(s["project"]["output_dir"], "processing_record.json").read_text()
    assert '"inner_filter"' in record or "correct_inner_filter" in record
    fmax = pd.read_csv(Path(s["project"]["output_dir"], "parafac_2comp_fmax.csv"), index_col=0)
    assert fmax.shape == (8, 2)


def test_inner_filter_skipped_without_absorbance(data_root, tmp_path):
    """A fluorometer alone (no absorbance): the correction is left out only with a reason."""
    s = _settings(data_root, tmp_path)
    table = pd.read_csv(tmp_path / "pairing.csv", dtype=str, keep_default_na=False)
    table = table.drop(columns=["abs_file", "abs_blank_file"])
    table.to_csv(tmp_path / "pairing.csv", index=False)
    s["inner_filter"].update(absorbance_path_length_cm=None, fluorescence_path_length_cm=None)
    raw = pipeline.load(s)
    assert "absorbance" not in raw
    with pytest.raises(SettingsError, match="path_length_cm"):
        pipeline.correct_until_raman(raw, s)
    s["inner_filter"]["apply"] = False
    with pytest.raises(SettingsError, match="skip_reason"):
        pipeline.correct_until_raman(raw, s)
    s["inner_filter"]["skip_reason"] = "no absorbance measured; samples diluted"
    s["project"]["already_done"] = ["inner_filter"]
    with pytest.raises(SettingsError, match="only one"):
        pipeline.correct_until_raman(raw, s)
    s["project"]["already_done"] = []

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        after = pipeline.correct_until_raman(raw, s)
        cor = pipeline.finish_corrections(after, s)
        idx = pipeline.compute_indices(after, s)
    names = [h["step"] for h in get_history(after)]
    assert "skip_inner_filter" in names and "correct_inner_filter" not in names
    assert names.index("skip_inner_filter") < names.index("subtract_blank")
    assert not after["ife_corrected"].any() and "ife_factor" not in after
    assert set(idx.columns) >= {"FI", "HIX", "BIX"}

    out = Path(s["project"]["output_dir"])
    pipeline.export_results(out, s, corrected=cor, indices=idx, figures=False)
    assert "no absorbance measured; samples diluted" in \
        (out / "processing_record.json").read_text(encoding="utf-8")
    back = pipeline.load_settings(out / "settings.toml")
    assert back["inner_filter"]["apply"] is False
    assert back["inner_filter"]["skip_reason"] == "no absorbance measured; samples diluted"


def _solvent_blank() -> np.ndarray:
    """A methanol-like blank: weaker C-H Raman band at 2840 cm-1, no water band."""
    raman = 1e7 / (1e7 / EX - 2840)
    return 0.6 * _gauss(EM[None, :], raman[:, None], 6.0) + 0.01


def test_raman_units_from_a_water_eem(data_root, tmp_path):
    """Samples in a solvent: the solvent blank is subtracted, the Raman area is water's."""
    s = _settings(data_root, tmp_path)
    _write(data_root / "solvent" / "MeOH.csv", eclipse_text("MeOH", EX, EM, _solvent_blank()))
    _write(data_root / "solvent" / "water.csv", eclipse_text("water", EX, EM, 1.5 * _blank()))
    table = pd.read_csv(tmp_path / "pairing.csv", dtype=str, keep_default_na=False)
    assert "eem_raman_file" in table  # in the draft, empty
    table["eem_blank_file"] = "solvent/MeOH.csv"
    table["eem_raman_file"] = ["solvent/water.csv"] * 6 + ["", ""]
    table.to_csv(tmp_path / "pairing.csv", index=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        raw = pipeline.load(s)
        after = pipeline.correct_until_raman(raw, s)
    load_params = {e["step"]: e["params"] for e in get_history(raw)}["load_dataset"]
    assert load_params["n_with_raman_water_eem"] == 6
    r = s["raman"]
    water = C.raman_area(raw["raman_intensity"], ex=r["ex"], em_range=tuple(r["em_range"]))
    blank = C.raman_area(raw["blank_intensity"], ex=r["ex"], em_range=tuple(r["em_range"]))
    np.testing.assert_allclose(after["raman_area"][:6], water[:6])
    np.testing.assert_allclose(after["raman_area"][6:], blank[6:])  # no water EEM: the blank
    assert list(after["raman_reference"].values) == ["water EEM"] * 6 + ["blank"] * 2
    ife = after["ife_factor"] if "ife_factor" in after else 1.0
    expected = (raw["intensity"] * ife - raw["blank_intensity"]) / water
    np.testing.assert_allclose(after["intensity"][:6], expected[:6], rtol=1e-10)
    params = {e["step"]: e["params"] for e in get_history(after)}["normalize_raman"]
    assert params["n_from_water_eem"] == 6 and params["n_from_blank"] == 2

    table.loc[0, "eem_raman_file"] = "solvent/nope.csv"
    table.to_csv(tmp_path / "pairing.csv", index=False)
    with pytest.raises(PairingError, match="eem_raman_file not found"):
        pipeline.load(s)


def _scan_text(name: str, shift: float = 3400.0, scale: float = 1.0) -> str:
    """A water emission scan at ex 350 as a Cary Eclipse CSV: title, header, data, log."""
    em = np.arange(360.0, 451.0, 1.0)
    y = scale * 2.0 * _gauss(em, 1e7 / (1e7 / 350 - shift), 6.0) + 0.01
    rows = "".join(f"{w:.1f},{v:.6f},\r\n" for w, v in zip(em, y, strict=True))
    return (f"{name},\r\nWavelength (nm),Intensity (a.u.),\r\n{rows}\r\n"
            "Method Log\r\nEx. Wavelength (nm),350.00\r\nEm. Slit (nm),5\r\n")


def test_raman_units_from_a_water_scan(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    _write(data_root / "solvent" / "blank_MeOH.csv",
           eclipse_text("blank_MeOH", EX, EM, _solvent_blank()))
    _write(data_root / "scans" / "water_350.csv", _scan_text("water_350", scale=1.5))
    table = pd.read_csv(tmp_path / "pairing.csv", dtype=str, keep_default_na=False)
    assert "raman_scan_file" in table  # in the draft, empty
    table["eem_blank_file"] = "solvent/blank_MeOH.csv"
    table["raman_scan_file"] = ["scans/water_350.csv"] * 7 + [""]
    table.to_csv(tmp_path / "pairing.csv", index=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        raw = pipeline.load(s)
        after = pipeline.correct_until_raman(raw, s)
    params = {e["step"]: e["params"] for e in get_history(raw)}["load_dataset"]
    assert params["n_with_raman_water_scan"] == 7 and params["raman_scan_ex"] == 350.0
    assert list(raw["raman_kind"].values) == ["scan"] * 7 + [""]
    assert int(raw["raman_intensity"].isel(sample=0).notnull().any("em").sum()) == 1  # one row
    em = np.arange(360.0, 451.0, 1.0)
    y = 1.5 * 2.0 * _gauss(em, 1e7 / (1e7 / 350 - 3400), 6.0) + 0.01
    inside = (em >= 381) & (em <= 426)
    np.testing.assert_allclose(after["raman_area"][:7], np.trapezoid(y[inside], em[inside]),
                               rtol=0.02)
    assert list(after["raman_reference"].values) == ["water scan"] * 7 + ["blank"]
    # the last sample takes its area from the methanol blank: eemkit says so
    texts = [str(w.message) for w in caught]
    assert any("not at water's 3400" in t for t in texts)
    hist = {e["step"]: e["params"] for e in get_history(after)}["normalize_raman"]
    assert hist["blank_peak_not_water"] == [str(raw["sample"].values[-1])]

    table["eem_raman_file"] = ["fluo/MilliQ.csv"] + [""] * 7
    table.to_csv(tmp_path / "pairing.csv", index=False)
    with pytest.raises(PairingError, match="keep one water measurement"):
        pipeline.load(s)


def test_raman_units_can_be_left_out_with_a_reason(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        raw = pipeline.load(s)
        s["raman"]["apply"] = False
        with pytest.raises(SettingsError, match="raman.skip_reason"):
            pipeline.correct_until_raman(raw, s)
        s["raman"]["skip_reason"] = "front-face measurement"
        s["project"]["already_done"] = ["raman"]
        with pytest.raises(SettingsError, match="keep only one"):
            pipeline.correct_until_raman(raw, s)
        s["project"]["already_done"] = []
        after = pipeline.correct_until_raman(raw, s)
        cor = pipeline.finish_corrections(after, s)
        idx = pipeline.compute_indices(after, s)
    names = [h["step"] for h in get_history(after)]
    assert "skip_raman" in names and "normalize_raman" not in names
    assert "raman_area" not in after.coords and not after["raman_normalized"].any()
    expected = raw["intensity"] * after["ife_factor"] - raw["blank_intensity"]
    np.testing.assert_allclose(after["intensity"], expected)
    assert set(idx.columns) >= {"FI", "HIX", "BIX"}
    out = Path(s["project"]["output_dir"])
    pipeline.export_results(out, s, corrected=cor, indices=idx, figures=False)
    assert "front-face measurement" in \
        (out / "processing_record.json").read_text(encoding="utf-8")
    back = pipeline.load_settings(out / "settings.toml")
    assert back["raman"]["apply"] is False


def test_extra_raman_shifts_from_settings(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    s["scatter"]["extra_raman_shifts_cm1"] = [2930]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        after = pipeline.correct_until_raman(pipeline.load(s), s)
        cor = pipeline.finish_corrections(after, s)
    hist = {e["step"]: e["params"] for e in get_history(cor)}["remove_scatter"]
    assert hist["extra_raman_shifts_cm1"] == [2930.0]
    s["scatter"]["extra_raman_shifts_cm1"] = ["x"]
    with pytest.raises(SettingsError, match="extra_raman_shifts_cm1"):
        pipeline.finish_corrections(after, s)
    s["scatter"]["extra_raman_shifts_cm1"] = [50]
    with pytest.raises(SettingsError, match="500-4500"):
        pipeline.finish_corrections(after, s)


def test_spectral_correction_from_settings(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    _write(tmp_path / "factors" / "ex.csv", "nm,factor\r\n200,2\r\n500,2\r\n")
    _write(tmp_path / "factors" / "em.csv", "nm,factor\r\n200,3\r\n700,3\r\n")
    s["spectral"].update(ex_factors="factors/ex.csv")  # relative to base
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        raw = pipeline.load(s)
        with pytest.raises(SettingsError, match="both"):
            pipeline.correct_until_raman(raw, s, base=tmp_path)
        plain = pipeline.correct_until_raman(raw, s | {"spectral": pipeline.DEFAULTS["spectral"]})
        s["spectral"].update(em_factors="factors/em.csv")
        corr = pipeline.correct_until_raman(raw, s, base=tmp_path)
    assert "applied" in corr.attrs["spectral_correction"]
    assert plain.attrs["spectral_correction"] == "none"
    # constant factors cancel in Raman units (sample and blank are both multiplied)
    np.testing.assert_allclose(corr["intensity"], plain["intensity"], rtol=1e-10)
    np.testing.assert_allclose(corr["spectral_correction_ex"], 2.0)


def test_explore_can_be_cancelled(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = pipeline.finish_corrections(pipeline.correct_until_raman(pipeline.load(s), s), s)
    with pytest.raises(Cancelled):
        pipeline.explore(ds, s, cancelled=lambda: True)


def test_unknown_excluded_sample_is_an_error(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    s["parafac"]["exclude"] = ["nope"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cor = pipeline.finish_corrections(pipeline.correct_until_raman(pipeline.load(s), s), s)
    with pytest.raises(SettingsError, match="nope"):
        pipeline.parafac_input(cor, s)


def test_raman_window_moves_when_ex_350_is_not_measured():
    s = pipeline.default_settings()
    with pytest.warns(EEMKitWarning, match="ex 350 nm is not measured"):
        ex, em = pipeline.raman_window(s, np.arange(250, 341, 10.0))
    assert ex == 340 and em == pytest.approx((369.2, 411.3))
    assert pipeline.raman_window(s, np.arange(250, 451, 10.0)) == (350.0, (381.0, 426.0))


def test_raman_window_set_by_hand_is_kept():
    s = pipeline.default_settings()
    s["raman"]["em_range"] = [380.0, 420.0]
    assert pipeline.raman_window(s, np.arange(250, 341, 10.0)) == (350.0, (380.0, 420.0))
    s = pipeline.default_settings()
    assert pipeline.raman_window(s, np.arange(250, 321, 10.0))[0] == 350.0  # 320 is too far


def test_cdom_metrics_without_the_default_baseline(data_root, tmp_path):
    s = _settings(data_root, tmp_path)
    ds = C.subtract_absorbance_blank(pipeline.load(s).sel(wavelength=slice(None, 600)))
    with pytest.warns(EEMKitWarning, match="without baseline correction"):
        table = pipeline.compute_absorbance(ds, s)
    assert table["a254"].notna().all()
    s["absorbance"]["baseline"] = [680.0, 700.0001]  # set by hand: still an error
    with pytest.raises(Exception, match="outside the measured"):
        pipeline.compute_absorbance(ds, s)
