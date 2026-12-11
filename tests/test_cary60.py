import numpy as np
import pytest
from conftest import cary60_text

from eemkit import EEMKitWarning, FileFormatError, get_history, mean_cycles, read_cary60


def test_reads_cycles_ascending_and_metadata(write):
    ds = read_cary60(write("A.csv", cary60_text()))
    assert ds["absorbance"].dims == ("cycle", "wavelength")
    assert ds.sizes == {"cycle": 3, "wavelength": 701}
    assert np.all(np.diff(ds.wavelength) > 0)
    assert ds.wavelength[0] == pytest.approx(200, abs=0.01)
    a = ds.attrs
    assert (a["instrument"], a["beam_mode"], a["baseline_correction"]) == \
        ("Cary 60", "Dual Beam", "Off")
    assert a["cycle_count"] == "3"
    # the file is written from 900 nm down; the first data row must end up last
    assert ds["absorbance"].values[0, -1] == pytest.approx(0.05 + 2 * np.exp(-0.015 * 700),
                                                          abs=1e-4)


def test_mean_cycles(write):
    ds = mean_cycles(read_cary60(write("A.csv", cary60_text())))
    assert ds["absorbance"].dims == ("wavelength",)
    np.testing.assert_allclose(ds["absorbance_sd"], 0.001, rtol=1e-6)
    assert ds.attrs["n_cycles"] == 3
    assert [h["step"] for h in get_history(ds)] == ["read_cary60", "mean_cycles"]


def test_single_cycle_has_nan_sd(write):
    with pytest.warns(EEMKitWarning, match="log says 3 cycles"):
        ds = mean_cycles(read_cary60(write("A.csv", cary60_text(n_cycles=1))))
    assert np.isnan(ds["absorbance_sd"]).all()


def test_wavelength_axis_differing_between_cycles(write):
    text = cary60_text()
    lines = text.split("\r\n")
    toks = lines[2].split(",")
    toks[2] = "901"
    lines[2] = ",".join(toks)
    with pytest.raises(FileFormatError, match="differs between cycles"):
        read_cary60(write("A.csv", "\r\n".join(lines)))


def test_not_absorbance_mode(write):
    with pytest.raises(FileFormatError, match="absorbance mode"):
        read_cary60(write("A.csv", cary60_text(y_title="%T")))


def test_eclipse_file_is_rejected(write):
    from conftest import eclipse_text

    with pytest.raises(FileFormatError):
        read_cary60(write("A.csv", eclipse_text()))


def _single(label: str, **params) -> str:
    return cary60_text(labels=[label], params={"Cycle Mode": "Off", "Cycle Count": "1",
                                               **params})


def _padded(text: str) -> str:
    """As saved again by a spreadsheet: every line with fewer than two commas padded."""
    return "\r\n".join(ln + "," * max(0, 2 - ln.count(",")) for ln in text.split("\r\n"))


@pytest.mark.parametrize("label", ["10ppm", "10ppm_u2", "S1_3"])
def test_single_scan_without_cycles(write, label):
    ds = read_cary60(write("A.csv", _single(label)))
    assert ds.sizes["cycle"] == 1 and int(ds.cycle[0]) == 1
    assert ds.attrs["sample_name"] == label  # the whole label: cycle mode was off


def test_single_scan_label_without_cycle_number_needs_no_log(write):
    with pytest.warns(EEMKitWarning, match="no log block"):
        ds = read_cary60(write("A.csv", cary60_text(labels=["10ppm_u2"], log=False)))
    assert ds.attrs["sample_name"] == "10ppm_u2"


def test_file_padded_by_a_spreadsheet(write):
    plain = read_cary60(write("A.csv", _single("5ppm")))
    padded = read_cary60(write("B.csv", _padded(_single("5ppm"))))
    np.testing.assert_array_equal(padded["absorbance"], plain["absorbance"])
    assert padded.attrs["instrument"] == "Cary 60"
    assert padded.attrs["collection_start"] == plain.attrs["collection_start"]


def test_several_scans_still_need_cycle_numbers(write):
    with pytest.raises(FileFormatError, match="is not '<sample>_<cycle>'"):
        read_cary60(write("A.csv", cary60_text(labels=["a", "b"])))
