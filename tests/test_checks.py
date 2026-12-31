"""All rows are invented; each one is built from the formula and then bent on purpose."""
import json
import pathlib

import pytest

from paper_number_check import read_file, run_checks
from paper_number_check.cli import main

EXAMPLE = pathlib.Path(__file__).parent.parent / "examples" / "invented_paper.xml"
SOLAR = ["cell", "Voc (V)", "Jsc (mA/cm2)", "FF", "PCE (%)"]


def table(head, *rows, cap=""):
    return {"paras": [], "tables": [[head, *map(list, rows)]], "caps": [cap]}


def text(*paras):
    return {"paras": list(paras), "tables": [], "caps": []}


def major(paper):
    return [f for f in run_checks(paper) if f["major"]]


def test_example_has_exactly_the_planted_contradictions():
    assert [f["check"] for f in major(read_file(EXAMPLE))] == ["p-value", "drug-loading", "solar-cell", "bragg"]


@pytest.mark.parametrize("sentence, expected", [
    ("t(28) = 2.05, p = 0.05", 0),
    ("t(28) = 1.20, p = 0.03", 1),
    ("t(28) = 1.80, p = 0.04", 0),  # one-tailed reading fits
    ("F(2, 57) = 1.10, p < 0.01", 1),
    ("F(2, 57) = 8.00, p < 0.01", 0),
    ("chi2(1) = 0.50, p = 0.01", 1),
])
def test_p_values(sentence, expected):
    assert len(major(text(sentence))) == expected


def test_solar_cell_rows():
    assert not major(table(SOLAR, ("a", "1.00", "20.00", "0.750", "15.00")))
    assert len(major(table(SOLAR, ("a", "1.00", "20.00", "0.750", "20.00")))) == 1


def test_solar_cell_small_drift_in_many_rows_is_one_finding():
    rows = [(str(i), f"{v:.2f}", f"{j:.2f}", f"{f:.3f}", f"{v * j * f * 1.08:.2f}") for i, (v, j, f) in enumerate([(1.01, 20.1, .71), (.98, 19.4, .69), (1.03, 21.2, .73), (.95, 18.8, .70)])]
    found = major(table(SOLAR, *rows))
    assert len(found) == 1 and found[0]["quote"].count("\n") == 4


@pytest.mark.parametrize("unit, current", [("A/m2", "200.0"), ("A m-2", "200.0"), ("mA cm-2", "20.00"), ("mA/cm2", "20.00")])
def test_solar_cell_units(unit, current):
    head = ["cell", "Voc (V)", f"Jsc ({unit})", "FF (%)", "PCE (%)"]
    assert not major(table(head, ("a", "1.00", current, "75.0", "15.0")))
    assert len(major(table(head, ("a", "1.00", current, "75.0", "19.0")))) == 1


def test_solar_cell_indoor_light_is_skipped():
    assert not major(table(SOLAR, ("a", "0.80", "0.15", "0.750", "30.00"), cap="Measured at 1000 lux"))


def test_solar_cell_printed_scatter_is_taken_into_account():
    assert not major(table(SOLAR, ("a", "0.40 (0.60)", "0.80 (1.20)", "0.40 (0.60)", "0.17 (0.43)")))


def test_drug_loading_needs_more_drug_than_carrier():
    assert len(major(text("The encapsulation efficiency was 40% and the drug loading was 55%."))) == 1
    assert not major(text("The encapsulation efficiency was 80% and the drug loading was 8%."))


def test_coulombic_efficiency():
    head = ["sample", "Charge capacity (mAh/g)", "Discharge capacity (mAh/g)", "Coulombic efficiency (%)"]
    assert not major(table(head, ("a", "500", "450", "90.0")))
    assert len(major(table(head, ("a", "500", "400", "95.0")))) == 1


def test_scherrer():
    head = ["sample", "2θ (deg)", "FWHM (deg)", "Crystallite size (nm)"]
    assert not major(table(head, ("a", "38.2", "0.42", "20.0")))
    assert len(major(table(head, ("a", "38.2", "0.42", "80.0")))) == 1


def test_command_line(capsys, tmp_path):
    assert main([str(EXAMPLE), "--json"]) == 0
    assert len(json.loads(capsys.readouterr().out)[0]["findings"]) == 4
    broken = tmp_path / "broken.xml"
    broken.write_text("<html/>")
    assert main([str(broken)]) == 2
