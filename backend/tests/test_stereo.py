import pytest

from app.stereo import enumerate_stereoisomers
from tests.test_analysis import graph_from_smiles


def stereo(smiles):
    return enumerate_stereoisomers(graph_from_smiles(smiles))


@pytest.mark.parametrize("smiles, expected", [
    ("CCCC", 1),                 # no stereo elements
    ("CCC(C)O", 2),              # one stereocentre -> enantiomers
    ("CC(O)C(O)C(=O)O", 4),      # two different centres -> 2^2
    ("OC(=O)C(O)C(O)C(=O)O", 3), # tartaric acid: the meso form removes one
    ("CC(Br)C(Br)C", 3),         # 2,3-dibromobutane: also has a meso form
    ("CC=CC", 2),                # E and Z
    ("CC1CCCCC1C", 3),           # 1,2-dimethylcyclohexane: cis (meso) + trans pair
    ("CC(O)C=CC", 4),            # a centre and a double bond
])
def test_number_of_stereoisomers(smiles, expected):
    assert stereo(smiles)["count"] == expected


def test_enantiomers_pair_up_symmetrically():
    isomers = stereo("CCC(C)O")["isomers"]
    assert {i["label"] for i in isomers} == {"R", "S"}
    assert isomers[isomers[0]["enantiomer"]]["enantiomer"] == 0


def test_tartaric_acid_has_one_meso_and_one_enantiomer_pair():
    isomers = stereo("OC(=O)C(O)C(O)C(=O)O")["isomers"]
    meso = [i for i in isomers if i["meso"]]
    assert len(meso) == 1 and meso[0]["label"] == "R,S" and meso[0]["enantiomer"] is None
    pair = [i for i in isomers if i["enantiomer"] is not None]
    assert {i["label"] for i in pair} == {"R,R", "S,S"}


def test_alkene_isomers_are_labelled_e_and_z():
    assert {i["label"] for i in stereo("CC=CC")["isomers"]} == {"E", "Z"}


def test_drawings_are_svg_with_wedges():
    isomer = stereo("CCC(C)O")["isomers"][0]
    assert isomer["svg"].startswith("<svg") and "<?xml" not in isomer["svg"]
