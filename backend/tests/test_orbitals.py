from rdkit import Chem

from app.chem import graph_to_3d
from tests.test_analysis import graph_from_smiles


def links(smiles):
    return graph_to_3d(graph_from_smiles(smiles))["p_links"]


def test_ethene_p_orbitals_are_parallel():
    result = links("C=C")
    assert len(result) == 1 and result[0]["alignment"] > 0.98


def test_planar_diene_has_aligned_p_orbitals_across_the_single_bond():
    result = {(l["a"], l["b"]): l for l in links("C=CC=C")}
    central = [l for l in result.values() if l["order"] == 1.0][0]
    assert central["alignment"] > 0.9


def test_carbonyl_oxygen_borrows_the_carbon_axis():
    data = graph_to_3d(graph_from_smiles("CC=O"))
    assert len(data["p_orbitals"]) == 2     # the carbonyl C and O


def test_alkane_has_no_p_orbitals():
    assert graph_to_3d(graph_from_smiles("CCCC"))["p_orbitals"] == []


def test_steric_hindrance_twists_biphenyl_and_breaks_conjugation():
    def ring_link(smiles):
        data = graph_to_3d(graph_from_smiles(smiles))
        mol = Chem.MolFromMolBlock(data["molblock"], removeHs=False)
        ring_bond = [l for l in data["p_links"] if l["order"] == 1.0 and
                     not mol.GetBondBetweenAtoms(l["a"], l["b"]).IsInRing()]
        return ring_bond[0]["alignment"]
    plain = ring_link("c1ccccc1-c1ccccc1")
    hindered = ring_link("Cc1cccc(C)c1-c1c(C)cccc1C")
    assert hindered < plain - 0.3
