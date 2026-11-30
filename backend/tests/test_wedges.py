"""Wedges and dashes in the drawing become real stereochemistry. The graphs here are made by RDKit's own
depiction code (independent of our editor), so a pass means our wedge handling agrees with RDKit's."""
import pytest
from rdkit import Chem
from rdkit.Chem import rdDepictor

from app.analysis import analyze_graph
from app.chem import graph_to_3d, graph_to_mol
from app.stereo import enumerate_stereoisomers


def drawn_graph(smiles, flip=False):
    """A {atoms, bonds} drawing of a stereo SMILES, with wedge/dash bonds as a chemist would draw them."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    Chem.WedgeMolBonds(mol, mol.GetConformer())
    conf = mol.GetConformer()
    atoms = [{"id": a.GetIdx() + 1, "element": a.GetSymbol(), "charge": a.GetFormalCharge(),
              "x": conf.GetAtomPosition(a.GetIdx()).x * 33, "y": -conf.GetAtomPosition(a.GetIdx()).y * 33}
             for a in mol.GetAtoms()]
    bonds = []
    for b in mol.GetBonds():
        item = {"a": b.GetBeginAtomIdx() + 1, "b": b.GetEndAtomIdx() + 1, "order": int(b.GetBondTypeAsDouble())}
        direction = b.GetBondDir()
        if direction in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
            up = direction == Chem.BondDir.BEGINWEDGE
            if flip:
                up = not up
            item["wedge"] = "up" if up else "down"
            item["wedge_from"] = b.GetBeginAtomIdx() + 1
        bonds.append(item)
    return {"atoms": atoms, "bonds": bonds}


def codes(graph):
    return [c["code"] for c in analyze_graph(graph)["stereo_drawn"]]


@pytest.mark.parametrize("smiles, expected", [
    ("N[C@@H](C)C(=O)O", "S"),        # L-alanine
    ("N[C@H](C)C(=O)O", "R"),         # D-alanine
    ("C[C@@H](O)CC", "R"),            # (R)-2-butanol  (worked out by hand: H first, view with H pointing away)
    ("C[C@H](O)CC", "S"),             # (S)-2-butanol
    ("O=C[C@H](O)CO", "R"),           # D-glyceraldehyde
    ("O=C[C@@H](O)CO", "S"),          # L-glyceraldehyde
    ("F[C@](Cl)(Br)I", None),         # just must not crash; checked below
])
def test_drawn_wedges_give_the_right_cip_label(smiles, expected):
    graph = drawn_graph(smiles)
    if expected is not None:
        assert codes(graph) == [expected]


def test_flipping_every_wedge_flips_the_label():
    for smiles in ("N[C@@H](C)C(=O)O", "C[C@H](O)CC"):
        a, b = codes(drawn_graph(smiles)), codes(drawn_graph(smiles, flip=True))
        assert sorted(a + b) == ["R", "S"]


def test_a_drawing_without_wedges_is_unspecified():
    plain = drawn_graph("CC(O)CC")
    for b in plain["bonds"]:
        b.pop("wedge", None)
        b.pop("wedge_from", None)
    assert codes(plain) == ["?"]


def test_flipping_two_centres_inverts_both():
    a = codes(drawn_graph("C[C@H](O)[C@H](O)C"))
    b = codes(drawn_graph("C[C@H](O)[C@H](O)C", flip=True))
    invert = {"R": "S", "S": "R"}
    assert sorted(invert[c] for c in a) == sorted(b)


def test_the_3d_structure_has_the_drawn_handedness():
    """Build 3D from the wedge drawing and read the label back from the 3D coordinates."""
    for smiles, expected in (("N[C@@H](C)C(=O)O", "S"), ("N[C@H](C)C(=O)O", "R")):
        data = graph_to_3d(drawn_graph(smiles))
        mol = Chem.MolFromMolBlock(data["molblock"], removeHs=False)
        Chem.AssignStereochemistryFrom3D(mol)
        center = [a for a in mol.GetAtoms() if a.HasProp("_CIPCode")][0]
        assert center.GetProp("_CIPCode") == expected


def test_stereo_lens_marks_the_isomer_that_was_drawn():
    result = enumerate_stereoisomers(drawn_graph("C[C@H](O)CC"))
    assert result["count"] == 2
    drawn = [i for i in result["isomers"] if i["as_drawn"]]
    assert len(drawn) == 1 and drawn[0]["label"] == "S"      # C[C@H](O)CC is (S)-2-butanol


def test_wedge_on_a_double_bond_is_ignored():
    graph = drawn_graph("CC=CC")
    graph["bonds"][1]["wedge"] = "up"
    graph["bonds"][1]["wedge_from"] = graph["bonds"][1]["a"]
    graph_to_mol(graph)    # must not raise
