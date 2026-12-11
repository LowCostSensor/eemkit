"""The command line on a small synthetic project (the same as test_pipeline)."""

import warnings
from pathlib import Path

import pandas as pd
import pytest
from test_pipeline import make_project

from eemkit import pipeline
from eemkit.cli import main
from eemkit.io.discover import scan_folder, suggest_pairing


@pytest.fixture
def project(tmp_path) -> Path:
    """A project file with relative paths, next to its pairing table."""
    data = make_project(tmp_path)  # tmp_path / "data"
    work = tmp_path / "work"
    work.mkdir()
    draft = suggest_pairing(scan_folder(data))
    draft["include"] = "yes"
    draft.to_csv(work / "pairing.csv", index=False)
    s = pipeline.default_settings()
    s["project"].update(data_root="../data", pairing="pairing.csv", output_dir="out")
    s["inner_filter"].update(absorbance_path_length_cm=1.0, fluorescence_path_length_cm=1.0)
    s["parafac"].update(ranks=[1, 2], n_init=2, max_iter=300)
    s["parafac"]["split_half"].update(n_init=1)
    s["parafac"]["final"].update(rank=2, n_init=2, max_iter=500)
    return pipeline.save_settings(s, work / "project.toml")


def test_check_reports_a_ready_project(project, capsys):
    assert main(["check", str(project)]) == 0
    out = capsys.readouterr().out
    assert "8 included" in out and "2 components" in out and out.rstrip().endswith("OK")


def test_check_lists_missing_settings(project, capsys):
    s = pipeline.load_settings(project)
    s["inner_filter"]["absorbance_path_length_cm"] = None
    pipeline.save_settings(s, project)
    assert main(["check", str(project)]) == 1
    assert "inner_filter.absorbance_path_length_cm is not set" in capsys.readouterr().out


def test_check_without_inner_filter_correction(project, capsys):
    s = pipeline.load_settings(project)
    s["inner_filter"].update(apply=False, absorbance_path_length_cm=None,
                             fluorescence_path_length_cm=None)
    pipeline.save_settings(s, project)
    assert main(["check", str(project)]) == 1
    out = capsys.readouterr().out
    assert "skip_reason" in out
    assert "absorbance_path_length_cm is not set" in out  # absorbance files are still paired
    assert "fluorescence_path_length_cm" not in out
    table = pd.read_csv(project.parent / "pairing.csv", dtype=str, keep_default_na=False)
    table[["abs_file", "abs_blank_file"]] = ""
    table.to_csv(project.parent / "pairing.csv", index=False)
    s["inner_filter"]["skip_reason"] = "no absorbance measured"
    pipeline.save_settings(s, project)
    assert main(["check", str(project)]) == 0
    assert "inner filter: not corrected (no absorbance measured)" in capsys.readouterr().out


def test_check_reports_water_eems_for_raman_units(project, capsys):
    table = pd.read_csv(project.parent / "pairing.csv", dtype=str, keep_default_na=False)
    table["eem_raman_file"] = ["fluo/MilliQ.csv"] * 3 + [""] * 5
    table.to_csv(project.parent / "pairing.csv", index=False)
    assert main(["check", str(project)]) == 0
    assert "water EEM (eem_raman_file) for 3 sample(s), from the blank for 5" in \
        capsys.readouterr().out


def test_check_reports_solvent_settings(project, capsys):
    s = pipeline.load_settings(project)
    s["raman"]["apply"] = False
    pipeline.save_settings(s, project)
    assert main(["check", str(project)]) == 1
    assert "raman.skip_reason" in capsys.readouterr().out
    s["raman"]["skip_reason"] = "front-face measurement"
    s["scatter"]["extra_raman_shifts_cm1"] = [3300]
    pipeline.save_settings(s, project)
    assert main(["check", str(project)]) == 0
    out = capsys.readouterr().out
    assert "Raman units: not computed (front-face measurement)" in out
    assert "Raman bands also removed at [3300.0] cm-1" in out


def test_run_writes_the_results_next_to_the_project(project, capsys):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert main(["run", str(project), "--jobs", "2", "--no-figures"]) == 0
    out = project.parent / "out"
    assert (out / "parafac_2comp_fmax.csv").is_file()
    assert (out / "parafac_exploration.csv").is_file()
    assert (out / "report.html").is_file()  # the report is written even without figures
    indices = pd.read_csv(out / "indices.csv", index_col=0)
    assert {"HIX", "a254", "SR"} <= set(indices.columns)
    assert "split-half" in capsys.readouterr().out


def test_run_refuses_an_output_folder_inside_the_data(project, capsys):
    data = project.parent.parent / "data"
    assert main(["run", str(project), "--output", str(data / "results")]) == 1
    assert "read-only" in capsys.readouterr().err
    assert not (data / "results").exists()


def test_bad_command_lines(project, capsys):
    assert main(["run", str(project), "--jobs", "0"]) == 2
    assert main(["check", str(project.parent / "missing.toml")]) == 1
    with pytest.raises(SystemExit):
        main(["nonsense"])
