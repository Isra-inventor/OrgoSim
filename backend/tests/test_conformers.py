import pytest

from app.conformers import rotatable_bonds, scan_dihedral
from tests.test_analysis import graph_from_smiles


@pytest.fixture(scope="module")
def butane_scan():
    return scan_dihedral(graph_from_smiles("CCCC"), 2, 3)


def energy_at(scan, theta):
    return [f["relative"] for f in scan["frames"] if f["theta"] == theta][0]


def test_central_bond_is_the_interesting_rotatable_bond():
    bonds = rotatable_bonds(graph_from_smiles("CCCC"))
    assert (bonds[0]["a"], bonds[0]["b"]) == (2, 3) and bonds[0]["interesting"]


def test_ring_bonds_are_not_rotatable():
    assert rotatable_bonds(graph_from_smiles("C1CCCCC1")) == []


# ---- chemistry correctness: the butane energy ordering ----

def test_anti_is_the_global_minimum(butane_scan):
    assert energy_at(butane_scan, 180) == 0.0
    assert all(f["relative"] >= 0 for f in butane_scan["frames"])


def test_gauche_is_above_anti_by_roughly_a_kilocalorie(butane_scan):
    assert 0.3 < energy_at(butane_scan, 60) < 1.5       # textbook: 0.9 kcal/mol


def test_eclipsed_is_above_gauche_and_fully_eclipsed_is_the_top(butane_scan):
    assert energy_at(butane_scan, 120) > energy_at(butane_scan, 60) + 2     # textbook: ~3.8 kcal/mol
    assert energy_at(butane_scan, 0) > energy_at(butane_scan, 120)          # CH3/CH3 clash is worst


def test_the_curve_is_symmetric_about_anti(butane_scan):
    for theta in (30, 60, 90, 120, 150):
        assert energy_at(butane_scan, theta) == pytest.approx(energy_at(butane_scan, 360 - theta), abs=0.15)


def test_butane_gets_the_textbook_reference(butane_scan):
    assert "textbook" in butane_scan
    assert "textbook" not in scan_dihedral(graph_from_smiles("CCCC"), 1, 2)


# ---- the Newman projection geometry ----

def test_scan_reaches_the_requested_dihedral(butane_scan):
    for frame in butane_scan["frames"]:
        difference = abs((frame["actual"] - frame["theta"] + 180) % 360 - 180)
        assert difference < 2.0


def test_newman_bearing_of_the_back_reference_equals_the_dihedral(butane_scan):
    for frame in butane_scan["frames"]:
        difference = abs((frame["back"][0] - frame["theta"] + 180) % 360 - 180)
        assert difference < 3.0
        assert min(frame["front"][0], 360 - frame["front"][0]) < 1.0    # front reference points straight up


def test_front_groups_are_about_120_degrees_apart(butane_scan):
    angles = sorted(butane_scan["frames"][3]["front"])
    gaps = [(angles[(i + 1) % 3] - angles[i]) % 360 for i in range(3)]
    assert all(100 < g < 140 for g in gaps)


def test_stationary_points_are_named(butane_scan):
    names = {m["name"] for m in butane_scan["stationary"]}
    assert {"anti", "gauche", "eclipsed", "fully eclipsed"} <= names


def test_bad_bond_is_rejected():
    with pytest.raises(ValueError):
        scan_dihedral(graph_from_smiles("CC=CC"), 2, 3)     # a double bond
