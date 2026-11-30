import pytest

from app.resonance import analyze_resonance
from tests.test_analysis import graph_from_smiles


def resonance(smiles):
    return analyze_resonance(graph_from_smiles(smiles))


def shown(result):
    return [c for c in result["contributors"] if c["shown"]]


def charges(contributor):
    return dict((a["id"], a["charge"]) for a in contributor["atoms"] if a["charge"])


@pytest.mark.parametrize("smiles", ["CCO", "C=C", "C=CC=C", "CC#N", "CCCC"])
def test_no_resonance_without_a_donor_or_acceptor(smiles):
    assert resonance(smiles)["count"] == 1


def test_acetate_has_two_equivalent_forms():
    result = resonance("CC(=O)[O-]")
    assert result["count"] == 2
    assert all(c["major"] for c in shown(result))
    # The negative charge is on a different oxygen in each form.
    assert sorted(list(charges(c))[0] for c in shown(result)) == [3, 4]


def test_benzene_has_two_equivalent_kekule_forms():
    result = resonance("c1ccccc1")
    assert result["count"] == 2
    assert all(c["major"] for c in shown(result))


def test_nitro_group_forms_are_equivalent():
    result = resonance("C[N+](=O)[O-]")
    assert result["count"] == 2 and all(c["major"] for c in shown(result))


def test_allyl_cation_forms_are_equivalent():
    result = resonance("C=C[CH2+]")
    assert result["count"] == 2 and all(c["major"] for c in shown(result))


def test_amide_neutral_form_is_the_major_one():
    result = resonance("CC(N)=O")
    major = [c for c in shown(result) if c["major"]]
    assert result["count"] == 2 and len(major) == 1
    assert charges(major[0]) == {}                       # the neutral form is the major one
    minor = [c for c in shown(result) if not c["major"]][0]
    assert sorted(charges(minor).values()) == [-1, 1]    # N+ and O-
    assert any("charge separation" in r["text"] for r in minor["why"])


def test_enolate_prefers_negative_charge_on_oxygen():
    result = resonance("C=C[O-]")
    major = [c for c in shown(result) if c["major"]][0]
    minor = [c for c in shown(result) if not c["major"]][0]
    assert charges(major) == {3: -1}   # O-
    assert charges(minor) == {1: -1}   # C-
    assert any("less electronegative" in r["text"] for r in minor["why"])


def test_enone_polar_forms():
    result = resonance("C=CC(C)=O")
    assert result["count"] == 3
    assert len([c for c in shown(result) if c["major"]]) == 1


def test_carbonyl_polarisation_for_a_ketone():
    result = resonance("CC(C)=O")
    minor = [c for c in shown(result) if not c["major"]][0]
    assert any("6 electrons" in r["text"] for r in minor["why"])    # C+ lacks an octet


def test_phenoxide_charge_moves_to_ortho_and_para_carbons():
    result = resonance("[O-]c1ccccc1")
    carbanion_only = [c for c in shown(result) if len(charges(c)) == 1 and 1 not in charges(c)]
    assert len(carbanion_only) == 3     # ortho, para, ortho'


def test_the_drawn_structure_is_always_listed_and_has_no_path():
    for smiles in ["CC(=O)[O-]", "CC(N)=O", "c1ccccc1"]:
        drawn = [c for c in resonance(smiles)["contributors"] if c["is_drawn"]]
        assert len(drawn) == 1 and drawn[0]["path"] == []


def test_acetate_arrows_are_the_textbook_pair():
    result = resonance("CC(=O)[O-]")
    other = [c for c in result["contributors"] if not c["is_drawn"]][0]
    arrows = other["path"][0]["arrows"]
    assert [(a["from"]["type"], a["to"]["type"]) for a in arrows] == [("lone_pair", "bond"), ("bond", "lone_pair")]


def test_hybrid_marks_partial_bonds_and_delta_charges():
    result = resonance("CC(=O)[O-]")
    assert len(result["hybrid"]["bonds"]) == 2      # both C-O bonds are between single and double
    assert sorted(a["id"] for a in result["hybrid"]["atoms"]) == [3, 4]
    assert all(a["sign"] == "-" and a["major"] for a in result["hybrid"]["atoms"])
