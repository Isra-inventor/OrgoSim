import pytest
from rdkit import Chem

from app.chem import graph_to_molblock, smiles_to_molblock


def atom(atom_id, element="C", charge=0):
    return {"id": atom_id, "element": element, "charge": charge}


def bond(a, b, order=1):
    return {"a": a, "b": b, "order": order}


def parse(molblock):
    """Read a mol block back into RDKit, keeping the hydrogens."""
    return Chem.MolFromMolBlock(molblock, removeHs=False)


# ---- SMILES input ----

def test_butane_has_14_atoms():
    assert parse(smiles_to_molblock("CCCC")).GetNumAtoms() == 14  # C4H10


@pytest.mark.parametrize("bad", ["", "C(C", "not a molecule"])
def test_bad_smiles_returns_none(bad):
    assert smiles_to_molblock(bad) is None


# ---- drawing (graph) input ----

def test_ethanol_graph():
    graph = {"atoms": [atom(1), atom(2), atom(3, "O")], "bonds": [bond(1, 2), bond(2, 3)]}
    mol = parse(graph_to_molblock(graph))
    assert mol.GetNumAtoms() == 9  # C2H6O
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == "CCO"


def test_ids_do_not_have_to_be_consecutive():
    # The student drew ids 1, 2, 3, deleted 2, then drew a new atom (id 4).
    graph = {"atoms": [atom(1), atom(3), atom(4)], "bonds": [bond(1, 3), bond(3, 4)]}
    mol = Chem.RemoveHs(parse(graph_to_molblock(graph)))
    assert Chem.MolToSmiles(mol) == "CCC"


def test_carbon_with_five_bonds_is_rejected():
    graph = {"atoms": [atom(i) for i in range(1, 7)], "bonds": [bond(1, i) for i in range(2, 7)]}
    with pytest.raises(ValueError, match="Atom 1 .*too many bonds"):
        graph_to_molblock(graph)


def test_charge_changes_allowed_valence():
    four_bonds = [bond(1, i) for i in range(2, 6)]
    neutral_n = {"atoms": [atom(1, "N")] + [atom(i) for i in range(2, 6)], "bonds": four_bonds}
    with pytest.raises(ValueError):
        graph_to_molblock(neutral_n)

    ammonium_like = {"atoms": [atom(1, "N", charge=1)] + [atom(i) for i in range(2, 6)], "bonds": four_bonds}
    mol = Chem.RemoveHs(parse(graph_to_molblock(ammonium_like)))
    assert Chem.MolToSmiles(mol) == "C[N+](C)(C)C"


def test_empty_drawing_is_rejected():
    with pytest.raises(ValueError, match="empty"):
        graph_to_molblock({"atoms": [], "bonds": []})


@pytest.mark.parametrize("graph, message", [
    ({"atoms": [atom(1), atom(1)], "bonds": []}, "share the id"),
    ({"atoms": [atom(1, "Xx")], "bonds": []}, "Unknown element"),
    ({"atoms": [atom(1)], "bonds": [bond(1, 2)]}, "does not exist"),
    ({"atoms": [atom(1)], "bonds": [bond(1, 1)]}, "itself"),
    ({"atoms": [atom(1), atom(2)], "bonds": [bond(1, 2, 4)]}, "Bond order"),
    ({"atoms": [atom(1), atom(2)], "bonds": [bond(1, 2), bond(2, 1)]}, "twice"),
])
def test_invalid_drawings_give_readable_errors(graph, message):
    with pytest.raises(ValueError, match=message):
        graph_to_molblock(graph)
