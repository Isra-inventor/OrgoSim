"""SN1 / SN2 / E1 / E2 predictions against textbook cases, plus checks that every mechanism is consistent."""
import pytest
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

from app.reactions import REAGENTS, predict_reaction, reagent_options
from tests.test_analysis import graph_from_smiles
from tests.test_wedges import drawn_graph


def predict(smiles, reagent, heat=False, solvent=None, graph=None):
    return predict_reaction(graph or graph_from_smiles(smiles), reagent, solvent, heat)


def roles(result):
    return dict((p["mechanism"], p["role"]) for p in result["pathways"])


def products(result, mechanism):
    path = [p for p in result["pathways"] if p["mechanism"] == mechanism][0]
    return dict((x["smiles"], x["role"]) for x in path["products"])


# ---- which mechanism is major (the usual flow chart) ----

def test_methyl_halide_is_always_sn2():
    result = predict("CBr", "naoh")
    assert roles(result) == {"SN2": "major"} and products(result, "SN2") == {"CO": "major"}


def test_primary_with_a_strong_nucleophile_and_base_is_sn2_with_a_little_e2():
    result = predict("CCCCBr", "naoet")
    assert roles(result) == {"SN2": "major", "E2": "minor"}
    assert products(result, "SN2") == {"CCCCOCC": "major"}


def test_primary_with_a_bulky_base_is_e2():
    result = predict("CCCCBr", "kotbu")
    assert roles(result) == {"E2": "major"} and products(result, "E2") == {"C=CCC": "major"}


def test_secondary_with_a_strong_base_is_e2_with_zaitsev_and_trans_major():
    result = predict("CC(Br)CC", "naoet", heat=True)
    assert roles(result) == {"E2": "major", "SN2": "minor"}
    assert products(result, "E2") == {"C/C=C/C": "major", "C/C=C\\C": "minor", "C=CCC": "minor"}


def test_secondary_with_a_bulky_base_gives_hofmann_major():
    result = predict("CC(Br)CC", "kotbu")
    assert roles(result) == {"E2": "major"}
    assert products(result, "E2")["C=CCC"] == "major"


def test_secondary_with_a_good_nucleophile_that_is_a_weak_base_is_sn2():
    result = predict("CC(Br)CC", "nacn")
    assert roles(result)["SN2"] == "major" and products(result, "SN2") == {"CCC(C)C#N": "major"}


def test_secondary_solvolysis_is_sn1_and_e1_and_heat_shifts_it_toward_e1():
    cold = roles(predict("CC(Br)CC", "h2o"))
    hot = roles(predict("CC(Br)CC", "h2o", heat=True))
    assert cold == {"SN1": "major", "E1": "minor"}
    assert hot == {"SN1": "minor", "E1": "major"}


def test_tertiary_with_a_strong_base_is_e2_only():
    result = predict("CC(C)(C)Br", "naoet")
    assert roles(result) == {"E2": "major"} and products(result, "E2") == {"C=C(C)C": "major"}


def test_tertiary_solvolysis_is_sn1():
    result = predict("CC(C)(C)Br", "h2o")
    assert roles(result) == {"SN1": "major", "E1": "minor"}
    assert products(result, "SN1") == {"CC(C)(C)O": "major"}


def test_tertiary_with_a_good_nucleophile_is_flagged_as_borderline():
    assert predict("CC(C)(C)Br", "nacn")["borderline"] is True
    assert predict("CC(C)(C)Br", "naoet")["borderline"] is False


# ---- carbocation rearrangements ----

def test_hydride_shift_gives_the_tertiary_alcohol_as_the_major_product():
    result = predict("CC(Br)C(C)C", "h2o")
    sn1 = products(result, "SN1")
    assert sn1["CCC(C)(C)O"] == "major"                              # 2-methyl-2-butanol
    minor = [s for s, r in sn1.items() if r == "minor"]
    assert minor and all("O" in s and s != "CCC(C)(C)O" for s in minor)       # the unrearranged 3-methyl-2-butanol is minor
    assert products(result, "E1")["CC=C(C)C"] == "major"            # 2-methyl-2-butene (Zaitsev)


def test_methyl_shift():
    result = predict("CC(Br)C(C)(C)C", "etoh")
    assert products(result, "SN1")["CCOC(C)(C)C(C)C"] == "major"
    assert products(result, "E1")["CC(C)=C(C)C"] == "major"         # tetrasubstituted alkene


def test_sn2_never_rearranges():
    result = predict("CC(Br)C(C)C", "nacn")
    assert products(result, "SN2") == {"CC(C)C(C)C#N": "major"}


# ---- stereochemistry ----

def label_of(smiles):
    mol = Chem.MolFromSmiles(smiles)
    rdCIPLabeler.AssignCIPLabels(mol)
    return [a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")]


def test_sn2_inverts_a_drawn_stereocentre():
    graph = drawn_graph("C[C@@H](Br)CC")            # (R)-2-bromobutane
    result = predict(None, "nacn", graph=graph)
    (smiles,) = products(result, "SN2")
    assert label_of(smiles) == ["S"]                # (S)-2-methylbutanenitrile: inversion


def test_sn1_gives_both_enantiomers():
    graph = drawn_graph("C[C@@H](Br)CC")
    result = predict(None, "h2o", graph=graph)
    assert sorted(label_of(s)[0] for s in products(result, "SN1")) == ["R", "S"]


# ---- things that should not react, and bad input ----

def test_neopentyl_halide_has_no_practical_reaction():
    result = predict("CC(C)(C)CBr", "naoh")
    assert result["available"] and result["pathways"] == []


def test_vinyl_halide_is_explained():
    result = predict("C=CBr", "naoh")
    assert result["available"] is False and "sp2" in result["message"]


def test_no_halide_is_explained():
    assert predict("CCO", "naoh")["available"] is False


def test_unknown_reagent_is_rejected():
    with pytest.raises(ValueError):
        predict("CBr", "nope")


def test_reagent_options():
    options = reagent_options()
    assert len(options["reagents"]) == len(REAGENTS) and {s["id"] for s in options["solvents"]} == {"protic", "aprotic"}


# ---- the mechanisms ----

CASES = [("CBr", "naoh"), ("CCCCBr", "naoet"), ("CC(Br)CC", "naoet"), ("CC(Br)CC", "h2o"), ("CC(Br)CC", "etoh"),
         ("CC(Br)C(C)C", "h2o"), ("CC(Br)C(C)(C)C", "meoh"), ("CC(C)(C)Br", "h2o"), ("CC(C)(C)Br", "kotbu"), ("CC(Br)CC", "nacn")]


@pytest.mark.parametrize("smiles, reagent", CASES)
def test_every_mechanism_is_consistent(smiles, reagent):
    result = predict(smiles, reagent)
    for path in result["pathways"]:
        data = path["mechanism_data"]
        ids = set(a["id"] for a in data["atoms"])
        totals = set(sum(a["charge"] for a in s["atoms"]) for s in data["states"])
        assert len(totals) == 1                                   # charge is conserved in every state
        for step in data["steps"]:
            assert 0 <= step["from"] < len(data["states"]) and 0 <= step["to"] < len(data["states"])
            assert step["arrows"]
            for arrow in step["arrows"]:
                for end in (arrow["from"], arrow["to"]):
                    members = [end["atom"]] if end["type"] == "lone_pair" else [end["a"], end["b"]]
                    assert all(m in ids for m in members)
        for state in data["states"]:
            present = set(a["id"] for a in state["atoms"])
            assert all(b["a"] in present and b["b"] in present for b in state["bonds"])


def test_the_arrows_of_the_textbook_mechanisms():
    sn2 = predict("CBr", "naoh")["pathways"][0]["mechanism_data"]["steps"]
    assert [(a["from"]["type"], a["to"]["type"]) for a in sn2[0]["arrows"]] == [("lone_pair", "bond"), ("bond", "lone_pair")]
    e2 = predict("CCCCBr", "kotbu")["pathways"][0]["mechanism_data"]["steps"]
    assert len(e2) == 1 and len(e2[0]["arrows"]) == 3                 # base -> H, C-H -> C=C, C-X -> X
    sn1 = predict("CC(Br)CC", "h2o")["pathways"][0]["mechanism_data"]["steps"]
    assert [s["title"] for s in sn1] == ["The leaving group leaves", "The nucleophile attacks", "Deprotonation"]
    shifted = predict("CC(Br)C(C)C", "h2o")["pathways"][0]["mechanism_data"]["steps"]
    assert "Carbocation rearrangement" in [s["title"] for s in shifted]


def test_the_energy_profiles_have_the_right_shape():
    sn2 = predict("CBr", "naoh")["pathways"][0]["energy"]
    sn1 = predict("CC(C)(C)Br", "h2o")["pathways"][0]["energy"]
    assert len([s for s in sn2 if s["ts"]]) == 1 and len([s for s in sn1 if s["ts"]]) == 2     # one hump vs two
    assert max(sn1, key=lambda s: s["y"])["label"].startswith("TS 1")                           # ionization is the slow step
